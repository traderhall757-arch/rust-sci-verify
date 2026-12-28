//! The functions of `scirs2_signal::wiener` that filter the spectrum of a signal, with the fix.
//! The filters on local windows, `wiener_filter_time` and `wiener_filter_2d`, have no copy here.

use scirs2_core::ndarray::{Array1, ArrayStatCompat, Ix1, SliceInfo, SliceInfoElem};
use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::wiener::{WienerConfig, wiener_filter_time};

/// ndarray's `s!` for one range. The original contains unsafe code, which this workspace forbids.
macro_rules! s {
    ($range:expr) => {
        SliceInfo::<[SliceInfoElem; 1], Ix1, Ix1>::try_from([SliceInfoElem::from($range)])
            .expect("one range for one axis")
    };
}

/// The Wiener filter on the spectrum for noise of the variance `noise_power` in each sample
/// ([`wiener_filter_freq`] without regularization), or of the power that the spectrum's median shows.
///
/// Within 1e-15 of the reference on `wiener_filter`, relative to max(|value|, scale), with the
/// scale the sum of the |x_k|.
///
/// # Errors
///
/// If `signal` is empty or `noise_power` is negative or NaN.
#[rustfmt::skip]
pub fn wiener_filter(
    signal: &Array1<f64>,
    noise_power: Option<f64>,
    window_size: Option<usize>,
) -> SignalResult<Array1<f64>> {
    let mut config = WienerConfig::default();

    if let Some(np) = noise_power {
        config.noise_power = Some(np);
    }

    if let Some(ws) = window_size {
        config.window_size = ws;
    }

    // Added to the power of a bin, the default would be the main part of the noise for small signals
    config.regularization = 0.0;

    // Use frequency-domain Wiener filter for efficiency
    wiener_filter_freq(signal, &config)
}

/// The Wiener filter on the spectrum: every bin X of the signal's discrete Fourier transform is
/// multiplied by |X|^2 / (|X|^2 + N + `regularization`). N is the signal's length times `noise_power`, or, if only
/// `prior_snr` is given, the signal's sum of squares over 1 + `prior_snr`.
///
/// Within 1e-15 of the reference on `wiener_filter` and `wiener_spectrum`, relative to max(|value|,
/// scale), with the scale the sum of the |x_k|.
///
/// # Errors
///
/// If `signal` is empty, or `noise_power` or `prior_snr` is negative or NaN.
#[rustfmt::skip]
pub fn wiener_filter_freq(
    signal: &Array1<f64>,
    config: &WienerConfig,
) -> SignalResult<Array1<f64>> {
    wiener_iterations(signal, config, 1)
}

/// The iterations of Lim and Oppenheim (1979, eq. 28).
#[rustfmt::skip]
fn wiener_iterations(
    signal: &Array1<f64>,
    config: &WienerConfig,
    iterations: usize,
) -> SignalResult<Array1<f64>> {
    let n = signal.len();
    let given = [config.noise_power, config.prior_snr];
    if given.iter().flatten().any(|v| v.is_nan() || *v < 0.0) {
        return Err(SignalError::ValueError(
            "The noise power and the prior SNR must not be negative".to_string(),
        ));
    }

    // Apply FFT to signal. The length is given because `fft` pads to a power of two without it,
    // which moves the bins
    let signal_vec = signal.to_vec();
    let fft_result = match scirs2_fft::fft(&signal_vec, Some(n)) {
        Ok(result) => result,
        Err(e) => {
            return Err(SignalError::ComputationError(format!(
                "Failed to compute FFT for Wiener filter: {}",
                e
            )))
        }
    };

    // The noise power in a bin: the sum of the noise's squares, which is n times its variance
    let noise_power = match (config.noise_power, config.prior_snr) {
        (Some(np), _) => np * n as f64,
        (None, Some(snr)) => signal.iter().map(|x| x * x).sum::<f64>() / (1.0 + snr),
        (None, None) => estimate_noise_bin_power(&fft_result),
    };

    // Apply Wiener filter in frequency domain
    // H(f) = |S(f)|² / (|S(f)|² + |N(f)|²)
    let mut filtered_fft = fft_result.clone();
    for (filtered, &freq_bin) in filtered_fft.iter_mut().zip(&fft_result) {
        for _ in 0..iterations {
            let power = filtered.norm_sqr();
            // An empty bin stays empty, also without noise and regularization
            if power > 0.0 {
                *filtered = freq_bin * (power / (power + noise_power + config.regularization));
            }
        }
    }

    // Inverse FFT to get filtered signal
    let ifft_result = match scirs2_fft::ifft(&filtered_fft, Some(n)) {
        Ok(result) => result,
        Err(e) => {
            return Err(SignalError::ComputationError(format!(
                "Failed to compute inverse FFT for Wiener filter: {}",
                e
            )))
        }
    };

    // Extract real part of result
    let denoised = Array1::from_iter(ifft_result.iter().take(n).map(|c| c.re));

    Ok(denoised)
}

/// The iterative Wiener filter: [`wiener_filter_freq`] with the gain from the last estimate's spectrum
/// in place of the signal's, `max_iterations` times. (In the time domain: the release's
/// `wiener_filter_time`, repeated.)
///
/// Within 1e-15 of the reference on `wiener_filter`, relative to max(|value|, scale), with the
/// scale the number of iterations times the sum of the |x_k|.
///
/// # Errors
///
/// As [`wiener_filter_freq`]; in the time domain as `wiener_filter_time`.
#[rustfmt::skip]
pub fn iterative_wiener_filter(
    signal: &Array1<f64>,
    config: &WienerConfig,
) -> SignalResult<Array1<f64>> {
    if config.frequency_domain {
        return wiener_iterations(signal, config, config.max_iterations);
    }

    // Initialize with noisy signal
    let mut current_estimate = signal.clone();

    // Iterative refinement
    for _ in 0..config.max_iterations {
        // Estimate signal power from current estimate
        let signal_power = estimate_signal_power(&current_estimate)?;

        // Skip iteration if signal power is too small
        if signal_power < config.regularization {
            break;
        }

        current_estimate = wiener_filter_time(&current_estimate, config)?;
    }

    Ok(current_estimate)
}

/// Spectral subtraction: the power P of every bin becomes max(P - `alpha` N, `beta` P), with N the
/// noise spectrum at this bin, and the phase stays. Without a noise spectrum, N is the power of the
/// first 5% of the samples (at most 100), times the signal's length over theirs.
///
/// Within 1e-15 of the reference on `spectral_subtraction` and `wiener_spectrum`, relative to
/// max(|value|, scale).
///
/// # Errors
///
/// If `signal` is empty, or has fewer than 80 samples and no noise spectrum is given.
#[rustfmt::skip]
pub fn spectral_subtraction(
    signal: &Array1<f64>,
    noise_power: Option<&Array1<f64>>,
    alpha: Option<f64>,
    beta: Option<f64>,
) -> SignalResult<Array1<f64>> {
    let n = signal.len();

    // Set default parameters
    let alpha_factor = alpha.unwrap_or(1.0);
    let beta_factor = beta.unwrap_or(0.01);

    // Apply FFT to signal. The length is given because `fft` pads to a power of two without it,
    // which moves the bins
    let signal_vec = signal.to_vec();
    let fft_result = match scirs2_fft::fft(&signal_vec, Some(n)) {
        Ok(result) => result,
        Err(e) => {
            return Err(SignalError::ComputationError(format!(
                "Failed to compute FFT for spectral subtraction: {}",
                e
            )))
        }
    };

    // Get noise _power spectrum
    let noise_spectrum = match noise_power {
        Some(np) => np.clone(),
        None => {
            // Estimate noise _power from the signal
            // (Use first 100ms or 5% of signal, whichever is smaller)
            let noise_samples = (n as f64 * 0.05).min(100.0) as usize;
            if noise_samples < 4 {
                return Err(SignalError::ValueError(
                    "Signal too short to estimate noise spectrum".to_string(),
                ));
            }

            // Use first few samples as noise estimate
            let noise_segment = signal.slice(s![0..noise_samples]);

            // Compute noise spectrum
            match scirs2_fft::fft(&noise_segment.to_vec(), Some(n)) {
                Ok(noise_fft) => {
                    // Convert to _power spectrum. The power of noise grows with the number of
                    // samples, and the signal has more of them
                    let longer = n as f64 / noise_samples as f64;
                    Array1::from_iter(
                        noise_fft
                            .iter()
                            .take(n / 2 + 1)
                            .map(|c| c.norm_sqr() * longer),
                    )
                }
                Err(e) => {
                    return Err(SignalError::ComputationError(format!(
                        "Failed to compute noise spectrum: {}",
                        e
                    )))
                }
            }
        }
    };

    // Apply spectral subtraction
    let mut filtered_fft = fft_result.clone();

    // Process only positive frequencies (up to Nyquist)
    for i in 0..=n / 2 {
        // Get magnitude and phase
        let mag = filtered_fft[i].norm();
        let phase = filtered_fft[i].arg();

        // Compute noise _power for this bin
        let noise_power = if i < noise_spectrum.len() {
            noise_spectrum[i]
        } else {
            noise_spectrum[noise_spectrum.len() - 1]
        };

        // Apply spectral subtraction
        // S(f) = max(|X(f)| - α|N(f)|, β|X(f)|)
        let new_mag = (mag.powi(2) - alpha_factor * noise_power)
            .max(beta_factor * mag.powi(2))
            .sqrt();

        // Reconstruct complex value with new magnitude and original phase
        filtered_fft[i] = Complex64::from_polar(new_mag, phase);

        // Apply to symmetric frequency (except DC; the Nyquist bin of an even length is its own
        // and has no imaginary part)
        if i > 0 {
            filtered_fft[n - i] = Complex64::from_polar(new_mag, -phase);
        }
    }

    // Inverse FFT to get filtered signal
    let ifft_result = match scirs2_fft::ifft(&filtered_fft, Some(n)) {
        Ok(result) => result,
        Err(e) => {
            return Err(SignalError::ComputationError(format!(
                "Failed to compute inverse FFT for spectral subtraction: {}",
                e
            )))
        }
    };

    // Extract real part of result
    let denoised = Array1::from_iter(ifft_result.iter().take(n).map(|c| c.re));

    Ok(denoised)
}

/// The Wiener filter with given spectra: every bin is multiplied by S / (S + N), with S and N the
/// power spectral densities of the signal and the noise at this bin (0 beyond their ends).
///
/// Within 1e-15 of the reference on `wiener_spectrum`, relative to max(|value|, scale), with the
/// signal's own spectrum and a flat noise.
///
/// # Errors
///
/// If `signal` is empty.
#[rustfmt::skip]
pub fn psd_wiener_filter(
    signal: &Array1<f64>,
    signal_psd: Option<&Array1<f64>>,
    noise_psd: Option<&Array1<f64>>,
) -> SignalResult<Array1<f64>> {
    let n = signal.len();

    // Apply FFT to signal. The length is given because `fft` pads to a power of two without it,
    // which moves the bins
    let signal_vec = signal.to_vec();
    let fft_result = match scirs2_fft::fft(&signal_vec, Some(n)) {
        Ok(result) => result,
        Err(e) => {
            return Err(SignalError::ComputationError(format!(
                "Failed to compute FFT for PSD Wiener filter: {}",
                e
            )))
        }
    };

    // Estimate signal PSD if not provided
    let s_psd = match signal_psd {
        Some(psd) => psd.clone(),
        None => {
            // Simple periodogram estimate
            let half_n = n / 2 + 1;
            let mut psd_est = Array1::zeros(half_n);
            for i in 0..half_n {
                psd_est[i] = fft_result[i].norm_sqr() / n as f64;
            }

            // Apply smoothing
            smooth_psd(&psd_est)
        }
    };

    // Estimate noise PSD if not provided
    let n_psd = match noise_psd {
        Some(psd) => psd.clone(),
        None => {
            // Use noise estimation method
            let noise_var = estimate_noise_bin_power(&fft_result) / n as f64;

            // Create flat noise PSD
            Array1::from_elem(n / 2 + 1, noise_var)
        }
    };

    // Apply Wiener filter in frequency domain
    let mut filtered_fft = fft_result.clone();

    // Process only positive frequencies (up to Nyquist)
    for i in 0..=n / 2 {
        // Get magnitude and phase
        let mag = filtered_fft[i].norm();
        let phase = filtered_fft[i].arg();

        // Get signal and noise PSDs for this bin
        let s_power = if i < s_psd.len() { s_psd[i] } else { 0.0 };
        let n_power = if i < n_psd.len() { n_psd[i] } else { 0.0 };

        // Compute Wiener filter gain
        // H(f) = S(f) / (S(f) + N(f))
        let wiener_gain = if s_power + n_power > 0.0 {
            s_power / (s_power + n_power)
        } else {
            0.0
        };

        // Apply gain
        let new_mag = mag * wiener_gain;

        // Reconstruct complex value
        filtered_fft[i] = Complex64::from_polar(new_mag, phase);

        // Apply to symmetric frequency (except DC; the Nyquist bin of an even length is its own
        // and has no imaginary part)
        if i > 0 {
            filtered_fft[n - i] = Complex64::from_polar(new_mag, -phase);
        }
    }

    // Inverse FFT to get filtered signal
    let ifft_result = match scirs2_fft::ifft(&filtered_fft, Some(n)) {
        Ok(result) => result,
        Err(e) => {
            return Err(SignalError::ComputationError(format!(
                "Failed to compute inverse FFT for PSD Wiener filter: {}",
                e
            )))
        }
    };

    // Extract real part
    let denoised = Array1::from_iter(ifft_result.iter().take(n).map(|c| c.re));

    Ok(denoised)
}

/// The power of white noise in a bin of a transform, from the median of the bins between 0 and the
/// Nyquist frequency.
#[rustfmt::skip]
fn estimate_noise_bin_power(spectrum: &[Complex64]) -> f64 {
    let bins = spectrum.len().div_ceil(2);
    let mut powers: Vec<f64> = spectrum[..bins]
        .iter()
        .skip(1)
        .map(|c| c.norm_sqr())
        .collect();
    if powers.is_empty() {
        return 0.0;
    }
    powers.sort_by(f64::total_cmp);
    let m = powers.len();
    (powers[(m - 1) / 2] + powers[m / 2]) / 2.0 / std::f64::consts::LN_2
}

/// The mean square of a signal about its mean.
#[rustfmt::skip]
fn estimate_signal_power(signal: &Array1<f64>) -> SignalResult<f64> {
    // Compute mean
    let mean = signal.mean_or(0.0);

    // Compute variance (_signal power)
    let power = signal.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / signal.len() as f64;

    Ok(power)
}

/// A moving average of a power spectral density.
#[rustfmt::skip]
fn smooth_psd(psd: &Array1<f64>) -> Array1<f64> {
    let n = psd.len();
    let mut smoothed = Array1::zeros(n);

    // Apply simple moving average smoothing
    let window_size = (n as f64 * 0.02).clamp(3.0, 15.0) as usize;
    let half_window = window_size / 2;

    for i in 0..n {
        let start = i.saturating_sub(half_window);
        let end = (i + half_window + 1).min(n);

        let sum = psd.slice(s![start..end]).sum();
        let count = end - start;

        smoothed[i] = sum / count as f64;
    }

    smoothed
}
