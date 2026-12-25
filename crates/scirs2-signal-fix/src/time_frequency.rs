//! `scirs2_signal::time_frequency`'s analytic signal with the fix, and the function that returns
//! its modulus. The five distributions of that module, which also have other frequencies after the
//! patch (finding 257), have no copy here; unit tests in the patch check them.

use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};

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
    let half = if n % 2 == 0 { n / 2 } else { (n + 1) / 2 };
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
