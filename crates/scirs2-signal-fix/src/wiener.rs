//! The functions of `scirs2_signal::wiener` that filter the spectrum of a signal, with the fix.
//! `wiener_filter` and `iterative_wiener_filter` call [`wiener_filter_freq`] and change with it.
//!
//! What the noise power is compared with is left as it is, see finding 258.

use scirs2_core::ndarray::{Array1, Ix1, SliceInfo, SliceInfoElem};
use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::wiener::WienerConfig;

/// ndarray's `s!` for one range. The original contains unsafe code, which this workspace forbids.
macro_rules! s {
    ($range:expr) => {
        SliceInfo::<[SliceInfoElem; 1], Ix1, Ix1>::try_from([SliceInfoElem::from($range)])
            .expect("one range for one axis")
    };
}

/// The Wiener filter on the spectrum: every bin X of the signal's discrete Fourier transform is
/// multiplied by |X|^2 / (|X|^2 + c), with c = `prior_snr` (or 1) times `noise_power` plus
/// `regularization`.
///
/// Within 1e-15 of the reference on `wiener_spectrum`, relative to max(|value|, scale), with the
/// scale the sum of the |x_k|.
///
/// # Errors
///
/// If `signal` is empty but the noise power is given.
///
/// # Panics
///
/// If `signal` is empty and the noise power is to be estimated.
#[rustfmt::skip]
pub fn wiener_filter_freq(
    signal: &Array1<f64>,
    config: &WienerConfig,
) -> SignalResult<Array1<f64>> {
    let n = signal.len();

    // Estimate noise power if not provided
    let noise_power = match config.noise_power {
        Some(np) => np,
        None => estimate_noise_power(signal)?,
    };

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

    // Apply Wiener filter in frequency domain
    // H(f) = |S(f)|² / (|S(f)|² + |N(f)|²)
    let mut filtered_fft = Vec::with_capacity(fft_result.len());

    for &freq_bin in &fft_result {
        // Compute power
        let power = freq_bin.norm_sqr();

        // Apply Wiener filter
        // If we have prior SNR, use it to guide the filtering
        let snr_factor = config.prior_snr.unwrap_or(1.0);

        // Wiener filter transfer function
        let wiener_gain = power / (power + snr_factor * noise_power + config.regularization);

        // Apply gain to frequency bin
        filtered_fft.push(freq_bin * wiener_gain);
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

/// Spectral subtraction: the power P of every bin becomes max(P - `alpha` N, `beta` P), with N the
/// noise spectrum at this bin, and the phase stays.
///
/// Within 1e-15 of the reference on `wiener_spectrum`, relative to max(|value|, scale), with the
/// noise spectrum that makes it the Wiener filter.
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
                    // Convert to _power spectrum
                    Array1::from_iter(
                        noise_fft
                            .iter()
                            .take(n / 2 + 1)
                            .map(|c| c.norm_sqr() / n as f64),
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
            let noise_var = estimate_noise_power(signal)?;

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
        let wiener_gain = if s_power + n_power > 1e-10 {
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

/// The noise power from the median absolute deviation.
#[rustfmt::skip]
fn estimate_noise_power(signal: &Array1<f64>) -> SignalResult<f64> {
    // Compute _signal median
    let mut values = signal.to_vec();
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    let median = if values.len() % 2 == 0 {
        (values[values.len() / 2 - 1] + values[values.len() / 2]) / 2.0
    } else {
        values[values.len() / 2]
    };

    // Compute median absolute deviation (MAD)
    let mut deviations = values
        .iter()
        .map(|&x| (x - median).abs())
        .collect::<Vec<f64>>();
    deviations.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    let mad = if deviations.len() % 2 == 0 {
        (deviations[deviations.len() / 2 - 1] + deviations[deviations.len() / 2]) / 2.0
    } else {
        deviations[deviations.len() / 2]
    };

    // Estimate noise variance (for Gaussian noise)
    // Scale factor 1.4826 makes MAD consistent with standard deviation for normal distribution
    let noise_std = 1.4826 * mad;
    let noise_var = noise_std.powi(2);

    Ok(noise_var)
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
