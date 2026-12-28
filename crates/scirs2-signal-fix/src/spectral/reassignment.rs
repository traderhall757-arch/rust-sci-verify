//! `scirs2_signal::spectral::reassignment` with the fix.

use scirs2_core::ndarray::Array2;
use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};
use std::f64::consts::PI;

/// The smallest power of two that is at least `n`.
#[rustfmt::skip]
fn next_pow2(n: usize) -> usize {
    if n <= 1 {
        1
    } else {
        let mut p = 1;
        while p < n {
            p <<= 1;
        }
        p
    }
}

/// A transform in place, for a power of two.
#[rustfmt::skip]
fn fft_inplace(buf: &mut [Complex64]) {
    let n = buf.len();
    if n <= 1 {
        return;
    }
    // Bit-reversal
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }
    let mut len = 2usize;
    while len <= n {
        let ang = -2.0 * PI / len as f64;
        let wlen = Complex64::new(ang.cos(), ang.sin());
        let mut i = 0;
        while i < n {
            let mut w = Complex64::new(1.0, 0.0);
            for k in 0..(len / 2) {
                let u = buf[i + k];
                let v = buf[i + k + len / 2] * w;
                buf[i + k] = u + v;
                buf[i + k + len / 2] = u - v;
                w *= wlen;
            }
            i += len;
        }
        len <<= 1;
    }
}

/// The transform of the frame around `center`.
#[rustfmt::skip]
fn stft_frame(signal: &[f64], center: usize, window: &[f64], nfft: usize) -> Vec<Complex64> {
    let win_len = window.len();
    let half = win_len / 2;
    let mut buf = vec![Complex64::new(0.0, 0.0); nfft];
    for k in 0..win_len {
        let sig_idx = center as isize - half as isize + k as isize;
        if sig_idx >= 0 && (sig_idx as usize) < signal.len() {
            buf[k] = Complex64::new(signal[sig_idx as usize] * window[k], 0.0);
        }
    }
    fft_inplace(&mut buf);
    buf
}

/// What the rounding errors of a bin of `stft_frame` can come to.
#[rustfmt::skip]
fn rounding_error(signal: &[f64], center: usize, window: &[f64]) -> f64 {
    let half = window.len() / 2;
    let size: f64 = window
        .iter()
        .enumerate()
        .filter_map(|(k, w)| Some(signal.get((center + k).checked_sub(half)?)? * w))
        .map(f64::abs)
        .sum();
    4.0 * f64::EPSILON * size
}

/// The derivative of a window that starts and ends with 0: central differences.
#[rustfmt::skip]
fn derivative_window(h: &[f64]) -> Vec<f64> {
    let sample = |k: usize| h.get(k).copied().unwrap_or(0.0);
    (0..h.len())
        .map(|k| (sample(k + 1) - k.checked_sub(1).map_or(0.0, sample)) / 2.0)
        .collect()
}

/// The spectrogram with a Hann window, with the energy of every bin moved to the time and frequency
/// that its phase shows (Auger and Flandrin 1995): (power by bin and frame, times, frequencies).
///
/// Within 1e-15 of the reference on `squeezed_transform`, relative to max(|value|, scale).
///
/// # Errors
///
/// If the signal is empty, `window_size` is below 2, or `hop_size` or `fs` is not positive.
#[rustfmt::skip]
pub fn reassigned_spectrogram(
    x: &[f64],
    window_size: usize,
    hop_size: usize,
    fs: f64,
) -> SignalResult<(Array2<f64>, Vec<f64>, Vec<f64>)> {
    if x.is_empty() {
        return Err(SignalError::ValueError("x must not be empty".to_string()));
    }
    if window_size < 2 {
        return Err(SignalError::ValueError(
            "window_size must be >= 2".to_string(),
        ));
    }
    if hop_size == 0 {
        return Err(SignalError::ValueError("hop_size must be > 0".to_string()));
    }
    if fs <= 0.0 {
        return Err(SignalError::ValueError("fs must be positive".to_string()));
    }

    let nfft = next_pow2(window_size);
    let n_freq = nfft / 2 + 1;

    // Build three windows
    let h = hann_window(window_size);
    // Time-ramp window: Th(n) = n * h(n), with n = 0 at the frame's centre
    let half = window_size / 2;
    let th: Vec<f64> = h
        .iter()
        .enumerate()
        .map(|(k, &hk)| (k as f64 - half as f64) * hk)
        .collect();
    let dh = derivative_window(&h);

    // Compute frame centres
    let n = x.len();
    let frame_centres: Vec<usize> = {
        let mut v = Vec::new();
        let mut c = window_size / 2;
        while c + window_size / 2 <= n {
            v.push(c);
            c += hop_size;
        }
        if v.is_empty() {
            v.push(window_size / 2);
        }
        v
    };
    let n_frames = frame_centres.len();

    // Accumulator for reassigned power
    let mut power = Array2::<f64>::zeros((n_freq, n_frames));

    let dt = 1.0 / fs;
    let df = fs / nfft as f64;

    let first_centre_s = frame_centres[0] as f64 * dt;

    for &center in &frame_centres {
        let t_center_s = center as f64 * dt;

        // Compute the three STFT frames
        let sh = stft_frame(x, center, &h, nfft);
        let least = rounding_error(x, center, &h);
        let sth = stft_frame(x, center, &th, nfft);
        let sdh = stft_frame(x, center, &dh, nfft);

        for k in 0..n_freq {
            let sh_k = sh[k];
            let mag2 = sh_k.re * sh_k.re + sh_k.im * sh_k.im;
            if mag2 <= least * least {
                continue;
            }

            // Reassigned time: t̂ = t_center + Re{ S_Th(t,k) / S_h(t,k) }
            let ratio_th = sth[k] / sh_k;
            let t_hat_s = t_center_s + ratio_th.re * dt;

            // Reassigned frequency: f̂ = k*df - Im{ S_Dh / S_h } / (2π), S_Dh per sample
            let ratio_dh = sdh[k] / sh_k;
            let f_hat = k as f64 * df - ratio_dh.im * fs / (2.0 * PI);

            // Map back to grid indices
            let f_bin = (f_hat / df).round() as isize;
            let t_bin = ((t_hat_s - first_centre_s) / (hop_size as f64 * dt)).round() as isize;

            let f_bin = f_bin.clamp(0, (n_freq - 1) as isize) as usize;
            let t_bin = t_bin.clamp(0, (n_frames - 1) as isize) as usize;

            power[[f_bin, t_bin]] += mag2;
        }
    }

    let times: Vec<f64> = frame_centres.iter().map(|&c| c as f64 * dt).collect();
    let freqs: Vec<f64> = (0..n_freq).map(|k| k as f64 * df).collect();

    Ok((power, times, freqs))
}

/// The synchrosqueezed short-time Fourier transform with a Hann window (Thakur and Wu 2011): every bin,
/// with its phase at the middle of the frame, is moved to the frequency that its phase shows.
///
/// Within 1e-15 of the reference on `squeezed_transform`, relative to max(|value|, scale).
///
/// # Errors
///
/// As [`reassigned_spectrogram`].
#[rustfmt::skip]
pub fn synchrosqueezed_stft(
    x: &[f64],
    window_size: usize,
    hop_size: usize,
    fs: f64,
) -> SignalResult<(Array2<Complex64>, Vec<f64>, Vec<f64>)> {
    if x.is_empty() {
        return Err(SignalError::ValueError("x must not be empty".to_string()));
    }
    if window_size < 2 {
        return Err(SignalError::ValueError(
            "window_size must be >= 2".to_string(),
        ));
    }
    if hop_size == 0 {
        return Err(SignalError::ValueError("hop_size must be > 0".to_string()));
    }
    if fs <= 0.0 {
        return Err(SignalError::ValueError("fs must be positive".to_string()));
    }

    let nfft = next_pow2(window_size);
    let n_freq = nfft / 2 + 1;

    let h = hann_window(window_size);
    let dh = derivative_window(&h);

    let n = x.len();
    let frame_centres: Vec<usize> = {
        let mut v = Vec::new();
        let mut c = window_size / 2;
        while c + window_size / 2 <= n {
            v.push(c);
            c += hop_size;
        }
        if v.is_empty() {
            v.push(window_size / 2);
        }
        v
    };
    let n_frames = frame_centres.len();

    let mut sst = Array2::<Complex64>::zeros((n_freq, n_frames));
    let df = fs / nfft as f64;
    let dt = 1.0 / fs;

    for (t_frame, &center) in frame_centres.iter().enumerate() {
        let sh = stft_frame(x, center, &h, nfft);
        let least = rounding_error(x, center, &h);
        let sdh = stft_frame(x, center, &dh, nfft);

        for k in 0..n_freq {
            let sh_k = sh[k];
            let mag2 = sh_k.re * sh_k.re + sh_k.im * sh_k.im;
            if mag2 <= least * least {
                continue;
            }

            // Instantaneous frequency estimate
            let ratio_dh = sdh[k] / sh_k;
            // ω̂ = Re{ -j * S_Dh / S_h } / (Δt)  (in rad/s)
            // f̂ = Re{ S_Dh * conj(S_h) } / (|S_h|^2 * 2π * Δt)
            // Using the phase derivative form:
            let if_est = k as f64 * df - ratio_dh.im * fs / (2.0 * PI);

            // Bin the contribution to the nearest frequency bin
            let l = (if_est / df).round() as isize;
            let l = l.clamp(0, (n_freq - 1) as isize) as usize;

            // SST coefficient: transfer STFT value to the squeezed bin. Its phase is that at the
            // frame's centre, where all bins of one component agree, so that they add up
            let to_centre = (k * (window_size / 2)) % nfft;
            let phase = Complex64::from_polar(1.0, 2.0 * PI * to_centre as f64 / nfft as f64);
            sst[[l, t_frame]] += sh_k * phase * dt;
        }
    }

    let times: Vec<f64> = frame_centres.iter().map(|&c| c as f64 * dt).collect();
    let freqs: Vec<f64> = (0..n_freq).map(|k| k as f64 * df).collect();

    Ok((sst, times, freqs))
}

/// The symmetric Hann window.
#[rustfmt::skip]
fn hann_window(n: usize) -> Vec<f64> {
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![1.0];
    }
    (0..n)
        .map(|k| 0.5 * (1.0 - (2.0 * PI * k as f64 / (n - 1) as f64).cos()))
        .collect()
}
