//! `scirs2_signal::higher_order`'s spectra of the third order with the fix. `detect_phase_coupling`,
//! `biamplitude` and `cumulative_bispectrum`, which change with the patch too, have no copy here; unit
//! tests in the patch check them.

use scirs2_core::ndarray::{Array1, Array2, Ix1, SliceInfo, SliceInfoElem};
use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::higher_order::{BicoherenceResult, HigherOrderConfig};

use crate::window;

/// ndarray's `s!` for one range. The original contains unsafe code, which this workspace forbids.
macro_rules! s {
    ($range:expr) => {
        SliceInfo::<[SliceInfoElem; 1], Ix1, Ix1>::try_from([SliceInfoElem::from($range)])
            .expect("one range for one axis")
    };
}

/// The magnitude of the bispectrum, the average of X(f1) X(f2) conj(X(f1 + f2)) over segments of
/// `nfft` samples that overlap by half, and the frequencies of its rows and columns.
///
/// Within 1e-15 of the reference on `bispectrum`, relative to max(|value|, scale).
///
/// # Errors
///
/// If the signal has fewer than 4 samples, `nfft` or the number of segments is 0, or the window is not known.
#[rustfmt::skip]
pub fn bispectrum(
    signal: &Array1<f64>,
    nfft: usize,
    window: Option<&str>,
    n_segments: Option<usize>,
    fs: f64,
) -> SignalResult<(Array2<f64>, Array1<f64>, Array1<f64>)> {
    // Create configuration
    let config = HigherOrderConfig {
        fs,
        nfft: Some(nfft),
        window: window.map(|w| w.to_string()),
        n_segments,
        ..HigherOrderConfig::default()
    };

    // Compute bispectrum
    let (spectra, _) = segment_spectra(signal, nfft, &config)?;
    let f1_axis = frequency_axis(nfft, fs);
    let f2_axis = f1_axis.clone();

    // Number of frequency bins
    let n_bins = f1_axis.len();
    let mut bis_mag = Array2::zeros((n_bins, n_bins));

    // The average of B(f1, f2) = X(f1) * X(f2) * X*(f1+f2) over the segments
    for i in 0..n_bins {
        for j in 0..=i {
            let k = (i + j) % nfft;
            let sum: Complex64 = spectra.iter().map(|x| x[i] * x[j] * x[k].conj()).sum();

            // Convert to magnitude, and mirror it
            let magnitude = sum.norm() / spectra.len() as f64;
            bis_mag[[i, j]] = magnitude;
            bis_mag[[j, i]] = magnitude;
        }
    }

    Ok((bis_mag, f1_axis, f2_axis))
}

/// The bicoherence of Kim and Powers (1979), between 0 and 1: the bispectrum over
/// sqrt(<|X(f1) X(f2)|^2> <|X(f1 + f2)|^2>), and 0 where f1 + f2 is above fs / 2 or there is no power.
///
/// Within 1e-15 of the reference on `bicoherence`, relative to max(|value|, scale).
///
/// # Errors
///
/// As [`bispectrum`].
#[rustfmt::skip]
pub fn bicoherence(
    signal: &Array1<f64>,
    nfft: usize,
    window: Option<&str>,
    n_segments: Option<usize>,
    fs: f64,
) -> SignalResult<BicoherenceResult> {
    // Create configuration
    let config = HigherOrderConfig {
        fs,
        nfft: Some(nfft),
        window: window.map(|w| w.to_string()),
        n_segments,
        ..HigherOrderConfig::default()
    };

    let (spectra, _) = segment_spectra(&normalized(signal), nfft, &config)?;
    let f1_axis = frequency_axis(nfft, fs);
    let f2_axis = f1_axis.clone();

    // Create the bicoherence
    let n_bins = f1_axis.len();
    let mut bicoherence = Array2::zeros((n_bins, n_bins));

    for i in 0..n_bins {
        for j in 0..=i.min(nfft / 2 - i) {
            let mut sum = Complex64::new(0.0, 0.0);
            let (mut pair_power, mut sum_power) = (0.0, 0.0);
            for x in &spectra {
                let pair = x[i] * x[j];
                sum += pair * x[i + j].conj();
                pair_power += pair.norm_sqr();
                sum_power += x[i + j].norm_sqr();
            }
            let norm_factor = pair_power.sqrt() * sum_power.sqrt();
            if norm_factor > 0.0 {
                // Rounding can take it above 1
                let value = (sum.norm() / norm_factor).min(1.0);
                bicoherence[[i, j]] = value;
                bicoherence[[j, i]] = value;
            }
        }
    }

    Ok((bicoherence, (f1_axis, f2_axis)))
}

/// The signal over its largest absolute value.
#[rustfmt::skip]
fn normalized(signal: &Array1<f64>) -> Array1<f64> {
    let largest = signal.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
    if largest > 0.0 {
        signal / largest
    } else {
        signal.clone()
    }
}

/// The frequencies of the bins.
#[rustfmt::skip]
fn frequency_axis(nfft: usize, fs: f64) -> Array1<f64> {
    (0..=nfft / 2)
        .map(|k| k as f64 * fs / nfft as f64)
        .collect()
}

/// The length of the segments, their distance and their number.
#[rustfmt::skip]
fn segment_layout(
    n: usize,
    nfft: usize,
    config: &HigherOrderConfig,
) -> SignalResult<(usize, usize, usize)> {
    if n < 4 {
        return Err(SignalError::ValueError(
            "Signal must have at least 4 data points".to_string(),
        ));
    }

    // Default segment size is nfft or signal length, whichever is smaller
    let segment_size = nfft.min(n);

    // Determine segment step based on overlap
    let overlap_samples = (segment_size as f64 * config.overlap).round() as usize;
    let step = segment_size - overlap_samples;

    if step == 0 {
        return Err(SignalError::ValueError(
            "Overlap too large, resulting in zero step size".to_string(),
        ));
    }

    // As many segments as fit, or fewer if so many are asked for
    let fitting = (n - overlap_samples) / step;
    let n_segments = config.n_segments.map_or(fitting, |segs| segs.min(fitting));
    if n_segments == 0 {
        return Err(SignalError::ValueError(
            "The number of segments must be at least 1".to_string(),
        ));
    }

    Ok((segment_size, step, n_segments))
}

/// The transform of every segment times the window, and the window.
#[rustfmt::skip]
fn segment_spectra(
    signal: &Array1<f64>,
    nfft: usize,
    config: &HigherOrderConfig,
) -> SignalResult<(Vec<Vec<Complex64>>, Array1<f64>)> {
    let (segment_size, step, n_segments) = segment_layout(signal.len(), nfft, config)?;
    let ones = Array1::ones(segment_size);
    let win = match &config.window {
        Some(window_name) => apply_window(&ones, window_name)?,
        None => ones,
    };

    let mut spectra = Vec::with_capacity(n_segments);
    for i in 0..n_segments {
        let start = i * step;
        let segment = &signal.slice(s![start..start + segment_size]) * &win;
        let mut spectrum = compute_fft(&segment, nfft)?;

        // A bin below this is rounding error, whose phase means nothing
        let least = 4.0 * f64::EPSILON * segment.iter().map(|x| x.abs()).sum::<f64>();
        for bin in &mut spectrum {
            if bin.norm() <= least {
                *bin = Complex64::new(0.0, 0.0);
            }
        }
        spectra.push(spectrum);
    }

    Ok((spectra, win))
}

/// A signal times a window.
#[rustfmt::skip]
fn apply_window(signal: &Array1<f64>, windowname: &str) -> SignalResult<Array1<f64>> {
    let n = signal.len();

    // Get the window function
    let win = window::get_window(windowname, n, true)?;

    // Apply the window
    let win_arr = Array1::from(win);
    let windowed = signal * &win_arr;

    Ok(windowed)
}

/// The transform with `nfft` bins.
#[rustfmt::skip]
fn compute_fft(signal: &Array1<f64>, nfft: usize) -> SignalResult<Vec<Complex64>> {
    let signal_vec = signal.to_vec();

    // Perform FFT
    let fft_result = match scirs2_fft::fft(&signal_vec, Some(nfft)) {
        Ok(result) => result,
        Err(_) => {
            return Err(SignalError::ComputationError(
                "Failed to compute FFT".to_string(),
            ))
        }
    };

    Ok(fft_result)
}

/// The skewness spectrum |B(f, f)| / P(f)^1.5, with the bispectrum and the power spectrum on the scale
/// of densities (Hinich 1982): independent values have their own skewness at every frequency.
///
/// Within 1e-15 of the reference on `skewness_spectrum`, relative to max(|value|, scale).
///
/// # Errors
///
/// As [`bispectrum`].
#[rustfmt::skip]
pub fn skewness_spectrum(
    signal: &Array1<f64>,
    nfft: usize,
    window: Option<&str>,
    fs: f64,
) -> SignalResult<(Array1<f64>, Array1<f64>)> {
    // Create configuration
    let config = HigherOrderConfig {
        fs,
        nfft: Some(nfft),
        window: window.map(|w| w.to_string()),
        ..HigherOrderConfig::default()
    };

    let (spectra, win) = segment_spectra(&normalized(signal), nfft, &config)?;
    let f1_axis = frequency_axis(nfft, fs);
    let count = spectra.len() as f64;
    let squares = count * win.iter().map(|w| w * w).sum::<f64>();
    let cubes = count * win.iter().map(|w| w * w * w).sum::<f64>();

    // Compute skewness spectrum: S(f) = B(f,f) / P(f)^1.5
    let mut skewness = Array1::zeros(f1_axis.len());
    for (i, value) in skewness.iter_mut().enumerate() {
        let power = spectra.iter().map(|x| x[i].norm_sqr()).sum::<f64>() / squares;
        if power > 0.0 {
            let sum: Complex64 = spectra
                .iter()
                .map(|x| x[i] * x[i] * x[2 * i % nfft].conj())
                .sum();
            *value = sum.norm() / cubes / power.powf(1.5);
        }
    }

    Ok((skewness, f1_axis))
}
