//! `scirs2_stats::spectral_density` with the fix.

use std::f64::consts::PI;

use scirs2_core::ndarray::{Array1, ArrayView1};
use scirs2_stats::error::{StatsError, StatsResult};
use scirs2_stats::spectral_density::{CrossSpectralResult, SpectralDensityResult, Window};

/// The symmetric window of `n` samples; `alpha` is Tukey's parameter.
#[rustfmt::skip]
fn window_coefficients(window: Window, n: usize, alpha: f64) -> Array1<f64> {
    let nf = n as f64;
    Array1::from_vec(
        (0..n)
            .map(|i| {
                let t = i as f64;
                match window {
                    Window::Rectangular => 1.0,
                    Window::Hann => 0.5 * (1.0 - (2.0 * PI * t / (nf - 1.0)).cos()),
                    Window::Hamming => 0.54 - 0.46 * (2.0 * PI * t / (nf - 1.0)).cos(),
                    Window::Blackman => {
                        0.42 - 0.5 * (2.0 * PI * t / (nf - 1.0)).cos()
                            + 0.08 * (4.0 * PI * t / (nf - 1.0)).cos()
                    }
                    Window::Bartlett => {
                        if n <= 1 {
                            1.0
                        } else {
                            1.0 - (2.0 * t / (nf - 1.0) - 1.0).abs()
                        }
                    }
                    Window::Tukey => {
                        let a = alpha.max(0.0).min(1.0);
                        if a == 0.0 {
                            1.0
                        } else if a >= 1.0 {
                            0.5 * (1.0 - (2.0 * PI * t / (nf - 1.0)).cos())
                        } else {
                            let boundary = a * (nf - 1.0) / 2.0;
                            if t < boundary {
                                0.5 * (1.0 - (PI * t / boundary).cos())
                            } else if t > (nf - 1.0) - boundary {
                                0.5 * (1.0 - (PI * ((nf - 1.0) - t) / boundary).cos())
                            } else {
                                1.0
                            }
                        }
                    }
                }
            })
            .collect(),
    )
}

/// The mean of the squared window.
#[rustfmt::skip]
fn window_power(w: &Array1<f64>) -> f64 {
    let n = w.len() as f64;
    if n == 0.0 {
        return 1.0;
    }
    w.iter().map(|&v| v * v).sum::<f64>() / n
}

/// The discrete Fourier transform at the frequencies that are not negative, by its definition.
#[rustfmt::skip]
fn rfft(x: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = x.len();
    let n_out = n / 2 + 1;
    let mut real = vec![0.0; n_out];
    let mut imag = vec![0.0; n_out];
    let nf = n as f64;
    for k in 0..n_out {
        let mut re = 0.0;
        let mut im = 0.0;
        for t in 0..n {
            let angle = 2.0 * PI * (k as f64) * (t as f64) / nf;
            re += x[t] * angle.cos();
            im -= x[t] * angle.sin();
        }
        real[k] = re;
        imag[k] = im;
    }
    (real, imag)
}

/// The one-sided density: every bin that has a negative frequency beside it counts twice.
#[rustfmt::skip]
fn dft_to_psd(real: &[f64], imag: &[f64], n: usize, fs: f64, win_power: f64) -> Vec<f64> {
    let n_out = real.len();
    let scale = 1.0 / (fs * (n as f64) * win_power);
    let mut psd = vec![0.0; n_out];
    for k in 0..n_out {
        let power = real[k] * real[k] + imag[k] * imag[k];
        psd[k] = power * scale;
        // Double for one-sided (except DC and Nyquist, which only an even n has)
        if k > 0 && 2 * k != n {
            psd[k] *= 2.0;
        }
    }
    psd
}

/// The one-sided density of `x` for a sampling frequency of 1, as
/// `scipy.signal.periodogram(x, window, detrend, scaling="density")` with a symmetric window;
/// `detrend` removes the mean.
///
/// # Errors
///
/// If `x` has fewer than 4 values.
#[rustfmt::skip]
pub fn periodogram(
    x: &ArrayView1<f64>,
    window: Window,
    detrend: bool,
) -> StatsResult<SpectralDensityResult> {
    let n = x.len();
    if n < 4 {
        return Err(StatsError::InsufficientData(
            "periodogram requires at least 4 data points".into(),
        ));
    }
    let fs = 1.0; // normalized sampling frequency
                  // Detrend (remove mean)
    let mean = if detrend {
        x.iter().sum::<f64>() / (n as f64)
    } else {
        0.0
    };
    // Apply window
    let w = window_coefficients(window, n, 0.5);
    let wp = window_power(&w);
    let windowed: Vec<f64> = (0..n).map(|i| (x[i] - mean) * w[i]).collect();

    let (real, imag) = rfft(&windowed);
    let psd_vec = dft_to_psd(&real, &imag, n, fs, wp);
    let n_out = psd_vec.len();
    let freqs = Array1::from_vec((0..n_out).map(|k| (k as f64) * fs / (n as f64)).collect());

    Ok(SpectralDensityResult {
        frequencies: freqs,
        psd: Array1::from_vec(psd_vec),
        n_segments: 1,
        bandwidth: fs / (n as f64),
    })
}

/// Welch's average of the densities of segments of `x`, each without its mean, as
/// `scipy.signal.welch(x, window, nperseg, noverlap)` with a symmetric window.
///
/// # Errors
///
/// If `x` has fewer than 8 values, or `segment_length` is not from 4 to the length of `x`.
#[rustfmt::skip]
pub fn welch(
    x: &ArrayView1<f64>,
    segment_length: Option<usize>,
    overlap: Option<f64>,
    window: Window,
) -> StatsResult<SpectralDensityResult> {
    let n = x.len();
    if n < 8 {
        return Err(StatsError::InsufficientData(
            "Welch's method requires at least 8 data points".into(),
        ));
    }
    let seg_len = segment_length.unwrap_or_else(|| {
        // Default: n/8, but at least 8
        let target = n / 8;
        target.max(8).min(n)
    });
    if seg_len < 4 || seg_len > n {
        return Err(StatsError::InvalidArgument(format!(
            "segment_length must be in [4, {}], got {}",
            n, seg_len
        )));
    }
    let overlap_frac = overlap.unwrap_or(0.5).max(0.0).min(0.99);
    let step = ((seg_len as f64) * (1.0 - overlap_frac)).round() as usize;
    let step = step.max(1);

    let fs = 1.0;
    let w = window_coefficients(window, seg_len, 0.5);
    let wp = window_power(&w);

    let n_freq = seg_len / 2 + 1;
    let mut avg_psd = vec![0.0_f64; n_freq];
    let mut n_segments = 0_usize;

    let mut start = 0;
    while start + seg_len <= n {
        // Extract segment and detrend
        let mean: f64 = (start..start + seg_len).map(|i| x[i]).sum::<f64>() / (seg_len as f64);
        let windowed: Vec<f64> = (0..seg_len).map(|i| (x[start + i] - mean) * w[i]).collect();
        let (real, imag) = rfft(&windowed);
        let psd = dft_to_psd(&real, &imag, seg_len, fs, wp);
        for k in 0..n_freq {
            avg_psd[k] += psd[k];
        }
        n_segments += 1;
        start += step;
    }

    if n_segments == 0 {
        return Err(StatsError::ComputationError(
            "Welch: no segments could be formed".into(),
        ));
    }

    for k in 0..n_freq {
        avg_psd[k] /= n_segments as f64;
    }

    let freqs = Array1::from_vec(
        (0..n_freq)
            .map(|k| (k as f64) * fs / (seg_len as f64))
            .collect(),
    );

    Ok(SpectralDensityResult {
        frequencies: freqs,
        psd: Array1::from_vec(avg_psd),
        n_segments,
        bandwidth: fs / (seg_len as f64),
    })
}

/// [`welch`] with `n_segments` segments that do not overlap, without a window (one segment more
/// where the values left over make one).
///
/// # Errors
///
/// If a segment has fewer than 4 values, `x` fewer than 8, or `n_segments` is 0.
#[rustfmt::skip]
pub fn bartlett(x: &ArrayView1<f64>, n_segments: usize) -> StatsResult<SpectralDensityResult> {
    let n = x.len();
    if n_segments == 0 || n_segments > n {
        return Err(StatsError::InvalidArgument(format!(
            "n_segments must be in [1, {}]",
            n
        )));
    }
    let seg_len = n / n_segments;
    if seg_len < 4 {
        return Err(StatsError::InsufficientData(
            "Bartlett: segments too short (< 4 points each)".into(),
        ));
    }
    // Bartlett = Welch with rectangular window and no overlap
    welch(x, Some(seg_len), Some(0.0), Window::Rectangular)
}

/// The one-sided cross-spectral density of `x` and `y`, as `scipy.signal.csd(x, y)` with the
/// settings of [`welch`], and the densities of both.
///
/// # Errors
///
/// As [`welch`], and if the lengths differ.
#[rustfmt::skip]
pub fn cross_spectral_density(
    x: &ArrayView1<f64>,
    y: &ArrayView1<f64>,
    segment_length: Option<usize>,
    overlap: Option<f64>,
    window: Window,
) -> StatsResult<CrossSpectralResult> {
    let n = x.len();
    if n != y.len() {
        return Err(StatsError::DimensionMismatch(format!(
            "x and y must have the same length (got {} and {})",
            n,
            y.len()
        )));
    }
    if n < 8 {
        return Err(StatsError::InsufficientData(
            "cross-spectral density requires at least 8 data points".into(),
        ));
    }
    let seg_len = segment_length.unwrap_or_else(|| (n / 8).max(8).min(n));
    if seg_len < 4 || seg_len > n {
        return Err(StatsError::InvalidArgument(format!(
            "segment_length must be in [4, {}]",
            n
        )));
    }
    let overlap_frac = overlap.unwrap_or(0.5).max(0.0).min(0.99);
    let step = ((seg_len as f64) * (1.0 - overlap_frac)).round() as usize;
    let step = step.max(1);

    let fs = 1.0;
    let w = window_coefficients(window, seg_len, 0.5);
    let wp = window_power(&w);

    let n_freq = seg_len / 2 + 1;
    let mut avg_csd_re = vec![0.0_f64; n_freq];
    let mut avg_csd_im = vec![0.0_f64; n_freq];
    let mut avg_psd_x = vec![0.0_f64; n_freq];
    let mut avg_psd_y = vec![0.0_f64; n_freq];
    let mut n_seg = 0_usize;

    let mut start = 0;
    while start + seg_len <= n {
        let x_mean: f64 = (start..start + seg_len).map(|i| x[i]).sum::<f64>() / (seg_len as f64);
        let y_mean: f64 = (start..start + seg_len).map(|i| y[i]).sum::<f64>() / (seg_len as f64);

        let wx: Vec<f64> = (0..seg_len)
            .map(|i| (x[start + i] - x_mean) * w[i])
            .collect();
        let wy: Vec<f64> = (0..seg_len)
            .map(|i| (y[start + i] - y_mean) * w[i])
            .collect();

        let (xr, xi) = rfft(&wx);
        let (yr, yi) = rfft(&wy);

        let scale = 1.0 / (fs * (seg_len as f64) * wp);
        for k in 0..n_freq {
            // Cross: conj(X) * Y = (xr - j*xi_neg)(yr + j*yi) but xi stored as -sin
            // X* = (xr, -xi), Y = (yr, yi)
            // X* * Y = (xr*yr + xi*yi) + j*(xr*yi - xi*yr)
            // But our rfft stores imag as -sin component, so conj(X) has imag = +xi
            let csd_re = (xr[k] * yr[k] + xi[k] * yi[k]) * scale;
            let csd_im = (xr[k] * yi[k] - xi[k] * yr[k]) * scale;
            let psd_x = (xr[k] * xr[k] + xi[k] * xi[k]) * scale;
            let psd_y = (yr[k] * yr[k] + yi[k] * yi[k]) * scale;
            let double = if k > 0 && 2 * k != seg_len { 2.0 } else { 1.0 };
            avg_csd_re[k] += csd_re * double;
            avg_csd_im[k] += csd_im * double;
            avg_psd_x[k] += psd_x * double;
            avg_psd_y[k] += psd_y * double;
        }
        n_seg += 1;
        start += step;
    }

    if n_seg == 0 {
        return Err(StatsError::ComputationError(
            "no segments formed for cross-spectral density".into(),
        ));
    }

    let ns = n_seg as f64;
    let mut magnitude = vec![0.0_f64; n_freq];
    let mut phase = vec![0.0_f64; n_freq];
    for k in 0..n_freq {
        avg_csd_re[k] /= ns;
        avg_csd_im[k] /= ns;
        avg_psd_x[k] /= ns;
        avg_psd_y[k] /= ns;
        magnitude[k] = (avg_csd_re[k] * avg_csd_re[k] + avg_csd_im[k] * avg_csd_im[k]).sqrt();
        phase[k] = avg_csd_im[k].atan2(avg_csd_re[k]);
    }

    let freqs = Array1::from_vec(
        (0..n_freq)
            .map(|k| (k as f64) * fs / (seg_len as f64))
            .collect(),
    );

    Ok(CrossSpectralResult {
        frequencies: freqs,
        csd_real: Array1::from_vec(avg_csd_re),
        csd_imag: Array1::from_vec(avg_csd_im),
        csd_magnitude: Array1::from_vec(magnitude),
        csd_phase: Array1::from_vec(phase),
        psd_x: Array1::from_vec(avg_psd_x),
        psd_y: Array1::from_vec(avg_psd_y),
    })
}
