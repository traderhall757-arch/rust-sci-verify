//! `scirs2_signal::filter::transform` with the fix.

use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};

use super::application::find_polynomial_roots;

/// Zeros, poles and gain of the filter `b` / `a`, highest power first: `scipy.signal.tf2zpk(b, a)`.
/// Leading zeros of `b` are skipped.
///
/// Within 1e-15 of the reference on `tf2zpk`, relative to each root's condition (see
/// [`find_polynomial_roots`]).
///
/// # Errors
///
/// If `a` is empty or starts with a number below 1e-15, or as [`find_polynomial_roots`].
#[rustfmt::skip]
pub fn tf_to_zpk(b: &[f64], a: &[f64]) -> SignalResult<(Vec<Complex64>, Vec<Complex64>, f64)> {
    if a.is_empty() || a[0].abs() < 1e-15 {
        return Err(SignalError::ValueError(
            "Invalid denominator coefficients".to_string(),
        ));
    }

    // Zeros are the roots of the numerator, poles those of the denominator
    let zeros = find_polynomial_roots(b)?;
    let poles = find_polynomial_roots(a)?;

    // Gain from the leading coefficients; leading zeros of `b` only lower its degree
    let leading = b.iter().copied().find(|&coeff| coeff != 0.0);
    let gain = leading.unwrap_or(0.0) / a[0];

    Ok((zeros, poles, gain))
}
