//! `scirs2_signal::spectral::legacy` with the fix.

use std::fmt::Debug;

use scirs2_core::numeric::{Complex64, Float, NumCast};
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::spectral::legacy::{PeriodogramResult, SpectrogramResult, StftResult};

use crate::detrend::detrend;
use crate::window::get_window;

/// The bins 0 to `nfft / 2` of the transform of a segment without its trend, times the window.
#[rustfmt::skip]
fn segment_spectrum(
    segment: &[f64],
    window: &[f64],
    nfft: usize,
    detrend_type: &str,
) -> SignalResult<Vec<Complex64>> {
    let mut padded: Vec<f64> = detrend(segment, Some(detrend_type))?
        .iter()
        .zip(window)
        .map(|(&x, &w)| x * w)
        .collect();
    padded.resize(nfft, 0.0);

    // Without its length, `fft` would pad to a power of two
    let mut spectrum = scirs2_fft::fft(&padded, Some(nfft))
        .map_err(|e| SignalError::ComputationError(format!("FFT computation error: {}", e)))?;
    spectrum.truncate(nfft / 2 + 1);
    Ok(spectrum)
}

/// `scipy.fft.rfftfreq(nfft, 1 / fs)`.
#[rustfmt::skip]
fn one_sided_frequencies(nfft: usize, fs: f64) -> Vec<f64> {
    (0..=nfft / 2)
        .map(|k| k as f64 * fs / nfft as f64)
        .collect()
}

/// What the squared magnitudes of the bins are multiplied by, for "density" or "spectrum".
#[rustfmt::skip]
fn one_sided_scale(window: &[f64], nfft: usize, fs: f64, scaling: &str) -> Vec<f64> {
    let scale = if scaling == "density" {
        1.0 / (fs * window.iter().map(|&w| w * w).sum::<f64>())
    } else {
        1.0 / window.iter().sum::<f64>().powi(2)
    };
    (0..=nfft / 2)
        .map(|k| {
            if k == 0 || 2 * k == nfft {
                scale
            } else {
                2.0 * scale
            }
        })
        .collect()
}

/// The power spectral density or power spectrum of `x`: `scipy.signal.periodogram(x, fs, window,
/// nfft, detrend, scaling=scaling)` with the symmetric window.
///
/// Within 1e-15 of the reference on `periodogram`, relative to max(|value|, scale), and on 1,500
/// random signals (finding 254, "Fix").
///
/// # Errors
///
/// If `x` is empty, `fs` is not positive, `nfft` is less than the length of `x`, or a name is
/// unknown.
#[rustfmt::skip]
pub fn periodogram<T>(
    x: &[T],
    fs: Option<f64>,
    window: Option<&str>,
    nfft: Option<usize>,
    detrend: Option<&str>,
    scaling: Option<&str>,
) -> PeriodogramResult
where
    T: Float + NumCast + Debug,
{
    // Validate input
    if x.is_empty() {
        return Err(SignalError::ValueError("Input array is empty".to_string()));
    }

    // Convert input to f64
    let x_f64: Vec<f64> = x
        .iter()
        .map(|&val| {
            NumCast::from(val).ok_or_else(|| {
                SignalError::ValueError(format!("Could not convert {:?} to f64", val))
            })
        })
        .collect::<SignalResult<Vec<_>>>()?;

    // Default parameters
    let fs_val = fs.unwrap_or(1.0);
    let nfft_val = nfft.unwrap_or(x_f64.len());
    let window_val = window.unwrap_or("boxcar");
    let detrend_val = detrend.unwrap_or("constant");
    let scaling_val = scaling.unwrap_or("density");

    // Validate parameters
    if fs_val <= 0.0 {
        return Err(SignalError::ValueError(format!(
            "Sampling frequency must be positive, got {}",
            fs_val
        )));
    }

    if nfft_val < x_f64.len() {
        return Err(SignalError::ValueError(format!(
            "NFFT must be at least as large as signal length, got {} < {}",
            nfft_val,
            x_f64.len()
        )));
    }

    // The window is symmetric
    let win = get_window(window_val, x_f64.len(), false)?;
    let spectrum = segment_spectrum(&x_f64, &win, nfft_val, detrend_val)?;
    let scale = one_sided_scale(&win, nfft_val, fs_val, scaling_val);
    let psd = spectrum
        .iter()
        .zip(&scale)
        .map(|(c, s)| c.norm_sqr() * s)
        .collect();

    Ok((one_sided_frequencies(nfft_val, fs_val), psd))
}

/// The same by Welch's method: `scipy.signal.welch(x, fs, window, nperseg, noverlap, nfft, detrend,
/// scaling=scaling)` with the symmetric window.
///
/// Within 1e-15 of the reference on `welch`, relative to max(|value|, scale), and on 1,500 random
/// signals (finding 254, "Fix").
///
/// # Errors
///
/// As `periodogram`, and if `x` is shorter than a segment or `noverlap` is not less than `nperseg`.
#[allow(clippy::too_many_arguments)]
#[rustfmt::skip]
pub fn welch<T>(
    x: &[T],
    fs: Option<f64>,
    window: Option<&str>,
    nperseg: Option<usize>,
    noverlap: Option<usize>,
    nfft: Option<usize>,
    detrend: Option<&str>,
    scaling: Option<&str>,
) -> PeriodogramResult
where
    T: Float + NumCast + Debug,
{
    // Validate input
    if x.is_empty() {
        return Err(SignalError::ValueError("Input array is empty".to_string()));
    }

    // Convert input to f64
    let x_f64: Vec<f64> = x
        .iter()
        .map(|&val| {
            NumCast::from(val).ok_or_else(|| {
                SignalError::ValueError(format!("Could not convert {:?} to f64", val))
            })
        })
        .collect::<SignalResult<Vec<_>>>()?;

    // Default parameters
    let fs_val = fs.unwrap_or(1.0);
    let nperseg_val = nperseg.unwrap_or(256.min(x_f64.len()));
    let noverlap_val = noverlap.unwrap_or(nperseg_val / 2);
    let nfft_val = nfft.unwrap_or(nperseg_val);
    let window_val = window.unwrap_or("hann");
    let detrend_val = detrend.unwrap_or("constant");
    let scaling_val = scaling.unwrap_or("density");

    // Validate parameters
    if fs_val <= 0.0 {
        return Err(SignalError::ValueError(format!(
            "Sampling frequency must be positive, got {}",
            fs_val
        )));
    }

    if nfft_val < nperseg_val {
        return Err(SignalError::ValueError(format!(
            "nfft must be at least as large as nperseg, got {} < {}",
            nfft_val, nperseg_val
        )));
    }

    if noverlap_val >= nperseg_val {
        return Err(SignalError::ValueError(format!(
            "noverlap must be less than nperseg, got {} >= {}",
            noverlap_val, nperseg_val
        )));
    }

    if x_f64.len() < nperseg_val {
        return Err(SignalError::ValueError(
            "Not enough data points for given nperseg and noverlap".to_string(),
        ));
    }

    // The window is symmetric
    let win = get_window(window_val, nperseg_val, false)?;

    // Average the squared magnitudes over the segments
    let step = nperseg_val - noverlap_val;
    let mut psd = vec![0.0; nfft_val / 2 + 1];
    let mut num_segments = 0;
    for segment in x_f64.windows(nperseg_val).step_by(step) {
        let spectrum = segment_spectrum(segment, &win, nfft_val, detrend_val)?;
        for (sum, c) in psd.iter_mut().zip(&spectrum) {
            *sum += c.norm_sqr();
        }
        num_segments += 1;
    }

    let scale = one_sided_scale(&win, nfft_val, fs_val, scaling_val);
    for (value, s) in psd.iter_mut().zip(&scale) {
        *value *= s / num_segments as f64;
    }

    Ok((one_sided_frequencies(nfft_val, fs_val), psd))
}

/// `x` with half a segment of zeros or of its end values on both sides.
#[rustfmt::skip]
fn apply_boundary(x: &[f64], nperseg: usize, boundary: &str) -> SignalResult<Vec<f64>> {
    match boundary {
        "zeros" => {
            // Pad with zeros on both sides
            let pad_len = nperseg / 2;
            let mut padded = vec![0.0; pad_len];
            padded.extend_from_slice(x);
            padded.extend(vec![0.0; pad_len]);
            Ok(padded)
        }
        "extend" => {
            // Pad with edge values
            let pad_len = nperseg / 2;
            let mut padded = vec![x[0]; pad_len];
            padded.extend_from_slice(x);
            padded.extend(vec![*x.last().unwrap_or(&0.0); pad_len]);
            Ok(padded)
        }
        "none" => {
            // No padding
            Ok(x.to_vec())
        }
        _ => Err(SignalError::ValueError(format!(
            "Unknown boundary option: {}",
            boundary
        ))),
    }
}

/// The short-time Fourier transform: the transform of every segment, detrended and windowed, not
/// scaled; one row for each frequency. The times are those of the segments' centers.
///
/// Within 1e-15 of the reference on `periodogram`, whose bins are those of one segment, relative to
/// max(|value|, scale), and on 1,000 random signals (finding 254, "Fix").
///
/// # Errors
///
/// As `welch`, for the signal with its padding.
#[allow(clippy::too_many_arguments)]
#[rustfmt::skip]
pub fn stft<T>(
    x: &[T],
    fs: Option<f64>,
    window: Option<&str>,
    nperseg: Option<usize>,
    noverlap: Option<usize>,
    nfft: Option<usize>,
    detrend: Option<&str>,
    boundary: Option<&str>,
    padded: Option<bool>,
) -> StftResult
where
    T: Float + NumCast + Debug,
{
    // Validate input
    if x.is_empty() {
        return Err(SignalError::ValueError("Input array is empty".to_string()));
    }

    // Convert input to f64
    let x_f64: Vec<f64> = x
        .iter()
        .map(|&val| {
            NumCast::from(val).ok_or_else(|| {
                SignalError::ValueError(format!("Could not convert {:?} to f64", val))
            })
        })
        .collect::<SignalResult<Vec<_>>>()?;

    // Default parameters
    let fs_val = fs.unwrap_or(1.0);
    let nperseg_val = nperseg.unwrap_or(256.min(x_f64.len()));
    let noverlap_val = noverlap.unwrap_or(nperseg_val / 2);
    let nfft_val = nfft.unwrap_or(nperseg_val);
    let window_val = window.unwrap_or("hann");
    let detrend_val = detrend.unwrap_or("constant");
    let boundary_val = boundary.unwrap_or("zeros");
    let padded_val = padded.unwrap_or(true);

    // Validate parameters
    if fs_val <= 0.0 {
        return Err(SignalError::ValueError(format!(
            "Sampling frequency must be positive, got {}",
            fs_val
        )));
    }

    if nfft_val < nperseg_val {
        return Err(SignalError::ValueError(format!(
            "nfft must be at least as large as nperseg, got {} < {}",
            nfft_val, nperseg_val
        )));
    }

    if noverlap_val >= nperseg_val {
        return Err(SignalError::ValueError(format!(
            "noverlap must be less than nperseg, got {} >= {}",
            noverlap_val, nperseg_val
        )));
    }

    // The window is symmetric
    let win = get_window(window_val, nperseg_val, false)?;

    // Apply boundary handling if needed
    let input_signal = if padded_val {
        apply_boundary(&x_f64, nperseg_val, boundary_val)?
    } else {
        x_f64.clone()
    };

    if input_signal.len() < nperseg_val {
        return Err(SignalError::ValueError(
            "Not enough data points for given nperseg and noverlap".to_string(),
        ));
    }

    // Output in (frequency, time) orientation: stft_output[freq_bin][time_frame]
    let step = nperseg_val - noverlap_val;
    let mut stft_output = vec![Vec::new(); nfft_val / 2 + 1];
    for segment in input_signal.windows(nperseg_val).step_by(step) {
        let spectrum = segment_spectrum(segment, &win, nfft_val, detrend_val)?;
        for (row, c) in stft_output.iter_mut().zip(spectrum) {
            row.push(c);
        }
    }

    // The times of the segments' centers in x, which starts after the padding
    let padding = (input_signal.len() - x_f64.len()) / 2;
    let first_center = nperseg_val / 2 - padding;
    let times = (0..stft_output[0].len())
        .map(|i| (first_center + i * step) as f64 / fs_val)
        .collect();

    Ok((one_sided_frequencies(nfft_val, fs_val), times, stft_output))
}

/// The power (mode "psd"), magnitude or phase of `stft` with zeros on both sides of `x`.
///
/// Within 1e-15 of the reference on `periodogram`, relative to max(|value|, scale), and on 500
/// random signals (finding 254, "Fix").
///
/// # Errors
///
/// As `stft`, and for another mode.
#[allow(clippy::too_many_arguments)]
#[rustfmt::skip]
pub fn spectrogram<T>(
    x: &[T],
    fs: Option<f64>,
    window: Option<&str>,
    nperseg: Option<usize>,
    noverlap: Option<usize>,
    nfft: Option<usize>,
    detrend: Option<&str>,
    scaling: Option<&str>,
    mode: Option<&str>,
) -> SpectrogramResult
where
    T: Float + NumCast + Debug,
{
    // Default parameters
    let mode_val = mode.unwrap_or("psd");
    let scaling_val = scaling.unwrap_or("density");

    // Compute STFT
    let (freqs, times, stft_values) = stft(
        x,
        fs,
        window,
        nperseg,
        noverlap,
        nfft,
        detrend,
        Some("zeros"),
        Some(true),
    )?;

    // Extract magnitude or phase based on mode
    let spectrogram_values: Vec<Vec<f64>> = match mode_val {
        "psd" => {
            // Power spectral density
            let fs_val = fs.unwrap_or(1.0);
            let nperseg_val = nperseg.unwrap_or(256.min(x.len()));
            let nfft_val = nfft.unwrap_or(nperseg_val);

            // The window that `stft` used
            let win = get_window(window.unwrap_or("hann"), nperseg_val, false)?;
            let scale = one_sided_scale(&win, nfft_val, fs_val, scaling_val);

            stft_values
                .iter()
                .zip(&scale)
                .map(|(row, s)| row.iter().map(|c| c.norm_sqr() * s).collect())
                .collect()
        }
        "magnitude" => {
            // Magnitude (absolute value)
            stft_values
                .iter()
                .map(|col| col.iter().map(|&c| c.norm()).collect())
                .collect()
        }
        "angle" | "phase" => {
            // Phase angle
            stft_values
                .iter()
                .map(|col| col.iter().map(|&c| c.arg()).collect())
                .collect()
        }
        "complex" => {
            return Err(SignalError::ValueError(
                "Mode 'complex' returns complex values and is not supported for spectrogram"
                    .to_string(),
            ));
        }
        _ => {
            return Err(SignalError::ValueError(format!(
                "Unknown mode option: {}, expected 'psd', 'magnitude', 'angle', or 'phase'",
                mode_val
            )));
        }
    };

    Ok((freqs, times, spectrogram_values))
}
