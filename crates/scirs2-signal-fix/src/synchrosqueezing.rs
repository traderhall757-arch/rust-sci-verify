//! `scirs2_signal::synchrosqueezing`'s short-time transform with the fix.

use scirs2_core::ndarray::Array2;
use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};
use std::f64::consts::PI;

/// The synchrosqueezed short-time Fourier transform with any window: the moduli of every frame's bins, each
/// added at the frequency that its phase shows. Bins below `gamma` (1e-8) are left out.
///
/// Within 1e-15 of the reference on `squeezed_transform`, relative to max(|value|, scale).
///
/// # Errors
///
/// If the signal is shorter than the window or `fft_size`, `hop` or `fs` is not valid.
#[rustfmt::skip]
pub fn stft_synchrosqueeze(
    signal: &[f64],
    window: &[f64],
    hop: usize,
    fft_size: Option<usize>,
    fs: f64,
    gamma: Option<f64>,
) -> SignalResult<Array2<f64>> {
    let win_len = window.len();
    if signal.len() < win_len {
        return Err(SignalError::ValueError(
            "signal must be at least as long as the window".to_string(),
        ));
    }
    if hop == 0 {
        return Err(SignalError::InvalidArgument("hop must be > 0".to_string()));
    }
    if fs <= 0.0 {
        return Err(SignalError::ValueError("fs must be positive".to_string()));
    }
    let nfft = match fft_size {
        Some(n) if n >= win_len => n,
        Some(n) => {
            return Err(SignalError::ValueError(format!(
                "fft_size ({n}) must be >= window length ({win_len})"
            )))
        }
        None => next_power_of_two(win_len),
    };
    let nfft = if nfft % 2 != 0 { nfft + 1 } else { nfft };

    let gamma_val = gamma.unwrap_or(1e-8);
    let n_frames = (signal.len().saturating_sub(win_len)) / hop + 1;
    let n_bins = nfft / 2 + 1;

    // Derivative window for instantaneous frequency: Dh[k] = h'(k), the
    // window's own (finite-difference) derivative -- *not* the time-ramp
    // window `k * h(k)` (that window computes the *group delay* / time
    // reassignment correction instead, see [`crate::spectral::reassignment`]
    // for the validated three-window reassignment formulation this mirrors).
    // Central differences, from one sample before the window to one after it, with zeros beyond its
    // ends: dh[k + 1] = (window[k + 1] - window[k - 1]) / 2.
    let sample = |k: usize| window.get(k).copied().unwrap_or(0.0);
    let dh: Vec<f64> = (0..win_len + 2)
        .map(|k| (sample(k) - k.checked_sub(2).map_or(0.0, sample)) / 2.0)
        .collect();

    let mut sst = Array2::<f64>::zeros((n_bins, n_frames));

    let df = fs / nfft as f64;

    for frame in 0..n_frames {
        let start = frame * hop;
        let end = (start + win_len).min(signal.len());
        let actual = end - start;

        let mut buf_h = vec![0.0f64; nfft];
        let mut buf_dh = vec![0.0f64; nfft];
        for k in 0..actual {
            buf_h[k] = signal[start + k] * window[k];
        }
        for (k, &d) in dh.iter().enumerate() {
            // The sample k - 1 of the frame. Where the signal has none, the next one takes its place
            let at = (start + k).saturating_sub(1).min(signal.len() - 1);
            buf_dh[(at + nfft - start) % nfft] += signal[at] * d;
        }

        let stft_h = raw_fft(&buf_h, nfft)?;
        let stft_dh = raw_fft(&buf_dh, nfft)?;

        for f in 0..n_bins {
            let sh = stft_h[f];
            let mag_sq = sh.norm_sqr();
            if mag_sq.sqrt() < gamma_val {
                continue;
            }
            // Instantaneous frequency estimate (reassignment formula):
            //   f̂ = f_nominal - Im{ S_Dh / S_h } · fs / 2π
            // where `S_Dh` is the STFT computed with the window's derivative
            // `Dh[k] = h'(k)`, per sample.
            let sdh = stft_dh[f];
            let ratio_dh = sdh / sh;
            let f_nominal = f as f64 * fs / nfft as f64;
            // Both transforms of a real signal are real at the two ends of the half spectrum, where a
            // rounding error could move the bin out of the range below
            let correction = if f == 0 || 2 * f == nfft {
                0.0
            } else {
                ratio_dh.im * fs / (2.0 * PI)
            };
            let if_hz = f_nominal - correction;

            if if_hz < 0.0 || if_hz > fs / 2.0 {
                continue;
            }

            let f_bin = (if_hz / df).round() as i64;
            if f_bin >= 0 && f_bin < n_bins as i64 {
                sst[[f_bin as usize, frame]] += mag_sq.sqrt();
            }
        }
    }

    Ok(sst)
}

/// The transform with `nfft` bins.
#[rustfmt::skip]
fn raw_fft(buf: &[f64], nfft: usize) -> SignalResult<Vec<Complex64>> {
    scirs2_fft::fft(buf, Some(nfft))
        .map_err(|e| SignalError::ComputationError(format!("FFT error: {e}")))
}

/// The smallest power of two that is at least `n`.
#[rustfmt::skip]
fn next_power_of_two(n: usize) -> usize {
    if n == 0 {
        return 1;
    }
    let mut p = 1usize;
    while p < n {
        p <<= 1;
    }
    p
}
