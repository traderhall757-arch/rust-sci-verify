//! `scirs2_signal::time_frequency`'s analytic signal with the fix, the function that returns
//! its modulus, and the reassigned spectrogram. The five distributions of that module, which also have other frequencies after the
//! patch (finding 257), have no copy here; unit tests in the patch check them.

use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::time_frequency::{ReassignedTfDistribution, TfDistribution};
use std::f64::consts::PI;

/// The analytic signal, as `scipy.signal.hilbert(x)`.
#[rustfmt::skip]
fn analytic_signal(x: &[f64]) -> SignalResult<Vec<Complex64>> {
    let n = x.len();
    // The length is given because `fft` and `ifft` pad to a power of two without it, which
    // moves the bins
    let spectrum = scirs2_fft::fft(x, Some(n))
        .map_err(|e| SignalError::ComputationError(format!("FFT error: {e}")))?;

    let mut h = vec![Complex64::new(0.0, 0.0); n];
    if n == 0 {
        return Ok(h);
    }
    h[0] = spectrum[0];
    let half = (n + 1) / 2;
    for i in 1..half {
        h[i] = spectrum[i] * 2.0;
    }
    if n % 2 == 0 {
        h[half] = spectrum[half];
    }

    let result = scirs2_fft::ifft(&h, Some(n))
        .map_err(|e| SignalError::ComputationError(format!("IFFT error: {e}")))?;
    Ok(result)
}

/// The envelope of the real signal `signal`, the modulus of its analytic signal, as
/// `numpy.abs(scipy.signal.hilbert(signal))`.
///
/// Within 1e-15 of the reference on `envelope`, relative to max(|value|, scale), with the scale
/// the sum of the |x_k|.
///
/// # Errors
///
/// If `signal` has fewer than 2 samples.
#[rustfmt::skip]
pub fn instantaneous_amplitude(signal: &[f64]) -> SignalResult<Vec<f64>> {
    if signal.len() < 2 {
        return Err(SignalError::ValueError(
            "Signal must have at least 2 samples".into(),
        ));
    }
    let z = analytic_signal(signal)?;
    Ok(z.iter().map(|c| c.norm()).collect())
}

/// The spectrogram, and the same energy moved to the time and frequency that the phase of each
/// bin shows (Auger and Flandrin 1995), with central differences for the derivative of the window.
///
/// Within 1e-15 of the reference on `reassigned_spectrogram`, relative to max(|value|, scale).
///
/// # Errors
///
/// If the window is empty or longer than the signal, or `hop_size` is 0.
#[rustfmt::skip]
pub fn reassigned_spectrogram(
    signal: &[f64],
    window: &[f64],
    hop_size: usize,
    n_freq: Option<usize>,
    fs: Option<f64>,
) -> SignalResult<ReassignedTfDistribution> {
    let n = signal.len();
    let win_len = window.len();
    if n < win_len {
        return Err(SignalError::ValueError(
            "Signal must be at least as long as the window".into(),
        ));
    }
    if win_len == 0 {
        return Err(SignalError::ValueError("The window is empty".into()));
    }
    if hop_size == 0 {
        return Err(SignalError::InvalidArgument("hop_size must be > 0".into()));
    }
    let fs_val = fs.unwrap_or(1.0);
    let nf = n_freq.unwrap_or(next_power_of_two(win_len));
    let nf = if nf < win_len {
        next_power_of_two(win_len)
    } else {
        nf
    };
    let nf = if nf % 2 != 0 { nf + 1 } else { nf };

    // The middle of the window
    let middle = (win_len as f64 - 1.0) / 2.0;

    // Derivative window, from one sample before the window to one after it:
    // d_window[k + 1] = (window[k + 1] - window[k - 1]) / 2
    let sample = |k: usize| window.get(k).copied().unwrap_or(0.0);
    let d_window: Vec<f64> = (0..win_len + 2)
        .map(|k| (sample(k) - k.checked_sub(2).map_or(0.0, sample)) / 2.0)
        .collect();

    // Time-weighted window (for group delay): t_window[k] = (k - middle) * window[k]
    let t_window: Vec<f64> = window
        .iter()
        .enumerate()
        .map(|(k, &w)| (k as f64 - middle) * w)
        .collect();

    let n_time = (n.saturating_sub(win_len)) / hop_size + 1;
    let n_freq_out = nf / 2 + 1;

    let mut orig_data = vec![0.0; n_time * n_freq_out];
    let mut reass_data = vec![0.0; n_time * n_freq_out];
    let mut reass_times = vec![0.0; n_time * n_freq_out];
    let mut reass_freqs = vec![0.0; n_time * n_freq_out];

    for frame in 0..n_time {
        let start = frame * hop_size;

        // Windowed frame
        let mut windowed = vec![0.0; nf];
        let mut d_windowed = vec![0.0; nf];
        let mut t_windowed = vec![0.0; nf];
        let mut size = 0.0;
        for k in 0..win_len {
            windowed[k] = signal[start + k] * window[k];
            t_windowed[k] = signal[start + k] * t_window[k];
            size += windowed[k].abs();
        }
        for (k, &d) in d_window.iter().enumerate() {
            // The sample k - 1 of the frame. Where the signal has none, the next one takes its place
            let at = (start + k).saturating_sub(1).min(n - 1);
            d_windowed[(at + nf - start) % nf] += signal[at] * d;
        }
        // A bin below this is rounding error, and has no phase
        let least = 4.0 * f64::EPSILON * size;

        // FFTs
        let stft_frame = scirs2_fft::fft(&windowed, Some(nf))
            .map_err(|e| SignalError::ComputationError(format!("FFT error: {e}")))?;
        let d_stft = scirs2_fft::fft(&d_windowed, Some(nf))
            .map_err(|e| SignalError::ComputationError(format!("FFT error: {e}")))?;
        let t_stft = scirs2_fft::fft(&t_windowed, Some(nf))
            .map_err(|e| SignalError::ComputationError(format!("FFT error: {e}")))?;

        let center_time = start as f64 + middle;

        for f in 0..n_freq_out {
            let mag_sq = stft_frame[f].re * stft_frame[f].re + stft_frame[f].im * stft_frame[f].im;
            orig_data[frame * n_freq_out + f] = mag_sq;

            if mag_sq > least * least {
                // Reassigned time: t_hat = t + Re(T_STFT / STFT)
                let t_ratio = t_stft[f] * stft_frame[f].conj() / mag_sq;
                let time_reass = (center_time + t_ratio.re) / fs_val;

                // Reassigned frequency: f_hat = f - Im(D_STFT / STFT) / (2*pi)
                let d_ratio = d_stft[f] * stft_frame[f].conj() / mag_sq;
                let freq_orig = f as f64 * fs_val / nf as f64;
                let freq_reass = freq_orig - d_ratio.im * fs_val / (2.0 * PI);

                reass_times[frame * n_freq_out + f] = time_reass;
                reass_freqs[frame * n_freq_out + f] = freq_reass;
            } else {
                reass_times[frame * n_freq_out + f] = center_time / fs_val;
                reass_freqs[frame * n_freq_out + f] = f as f64 * fs_val / nf as f64;
            }
        }
    }

    // Accumulate reassigned energy
    let time_axis: Vec<f64> = (0..n_time)
        .map(|t| ((t * hop_size) as f64 + middle) / fs_val)
        .collect();
    let freq_axis: Vec<f64> = (0..n_freq_out)
        .map(|f| f as f64 * fs_val / nf as f64)
        .collect();

    // Map reassigned energy to nearest bin
    let dt = hop_size as f64 / fs_val;
    let df = fs_val / nf as f64;

    for frame in 0..n_time {
        for f in 0..n_freq_out {
            let idx = frame * n_freq_out + f;
            let energy = orig_data[idx];
            let rt = reass_times[idx];
            let rf = reass_freqs[idx];

            // Find nearest bin
            let t_bin = if dt > 0.0 {
                let tb = ((rt - time_axis[0]) / dt).round() as i64;
                tb.max(0).min(n_time as i64 - 1) as usize
            } else {
                frame
            };
            let f_bin = if df > 0.0 {
                let fb = ((rf - freq_axis[0]) / df).round() as i64;
                fb.max(0).min(n_freq_out as i64 - 1) as usize
            } else {
                f
            };

            reass_data[t_bin * n_freq_out + f_bin] += energy;
        }
    }

    let original = TfDistribution {
        data: orig_data,
        n_time,
        n_freq: n_freq_out,
        time_axis: time_axis.clone(),
        freq_axis: freq_axis.clone(),
    };
    let reassigned = TfDistribution {
        data: reass_data,
        n_time,
        n_freq: n_freq_out,
        time_axis,
        freq_axis,
    };

    Ok(ReassignedTfDistribution {
        original,
        reassigned,
        reassigned_times: reass_times,
        reassigned_freqs: reass_freqs,
    })
}

/// The smallest power of two that is at least `n`.
#[rustfmt::skip]
fn next_power_of_two(n: usize) -> usize {
    let mut p = 1;
    while p < n {
        p <<= 1;
    }
    p
}
