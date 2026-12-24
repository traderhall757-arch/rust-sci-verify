//! `scirs2_signal::hilbert` with the fix.

use std::fmt::Debug;

use scirs2_core::numeric::{Complex64, Float, NumCast};
use scirs2_signal::error::{SignalError, SignalResult};

/// The analytic signal of the real signal `x`, as `scipy.signal.hilbert(x)`:
/// the discrete Fourier transform with the positive frequencies doubled and
/// the negative ones left out, transformed back.
///
/// Within 2e-15 of the reference on `hilbert`, relative to
/// max(|value|, scale), with the scale the sum of the |x_k|.
///
/// # Errors
///
/// If `x` is empty.
#[rustfmt::skip]
pub fn hilbert<T>(x: &[T]) -> SignalResult<Vec<Complex64>>
where
    T: Float + NumCast + Debug,
{
    // Check input
    if x.is_empty() {
        return Err(SignalError::ValueError("Input array is empty".to_string()));
    }

    // Input length
    let n = x.len();

    // Convert input to a vector of f64
    let signal: Vec<f64> = x
        .iter()
        .map(|&val| {
            NumCast::from(val)
                .ok_or_else(|| SignalError::ValueError(format!("Could not convert {val:?} to f64")))
        })
        .collect::<SignalResult<Vec<_>>>()?;

    // Compute FFT of the input signal. The length is given because, without
    // it, `fft` and `ifft` pad to the next power of two, which changes the
    // transform (and the frequencies `h` below stands for).
    let spectrum = scirs2_fft::fft(&signal, Some(n))
        .map_err(|e| SignalError::ComputationError(format!("FFT computation error: {e}")))?;

    // Create the frequency domain filter for the analytic signal
    // For a proper analytic signal (SciPy-compatible), we need to:
    // 1. Keep the DC component (0 frequency) unchanged: h[0] = 1
    // 2. Double the positive frequencies: h[1..n/2] = 2
    // 3. Keep the Nyquist component unchanged (even length): h[n/2] = 1
    // 4. Zero out the negative frequencies: h[n/2+1..] = 0
    let mut h = vec![Complex64::new(1.0, 0.0); n];

    if n.is_multiple_of(2) {
        // Even length case
        h[0] = Complex64::new(1.0, 0.0); // DC component
        h[n / 2] = Complex64::new(1.0, 0.0); // Nyquist component

        // Positive frequencies (multiply by 2 to create analytic signal)
        h.iter_mut().take(n / 2).skip(1).for_each(|val| {
            *val = Complex64::new(2.0, 0.0);
        });

        // Negative frequencies (set to 0)
        h.iter_mut().skip(n / 2 + 1).for_each(|val| {
            *val = Complex64::new(0.0, 0.0);
        });
    } else {
        // Odd length case
        h[0] = Complex64::new(1.0, 0.0); // DC component

        // Positive frequencies (multiply by 2 to create analytic signal)
        h.iter_mut().take(n.div_ceil(2)).skip(1).for_each(|val| {
            *val = Complex64::new(2.0, 0.0);
        });

        // Negative frequencies (set to 0)
        h.iter_mut().skip(n.div_ceil(2)).for_each(|val| {
            *val = Complex64::new(0.0, 0.0);
        });
    }

    // Apply the filter in frequency domain
    let filtered_spectrum: Vec<Complex64> = spectrum
        .iter()
        .zip(h.iter())
        .map(|(&s, &h)| s * h)
        .collect();

    // Compute inverse FFT using scirs2_fft
    let analytic_signal = scirs2_fft::ifft(&filtered_spectrum, Some(n))
        .map_err(|e| SignalError::ComputationError(format!("IFFT computation error: {e}")))?;

    Ok(analytic_signal)
}
