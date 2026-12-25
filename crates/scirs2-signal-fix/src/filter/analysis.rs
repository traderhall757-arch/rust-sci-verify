//! `scirs2_signal::filter::analysis` on the fixed functions of [`super::application`]. The code
//! here is the release's.

use scirs2_core::numeric::Complex64;
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::filter::analysis::FilterStability;

use super::application::{evaluate_transfer_function, find_polynomial_roots};

/// Magnitude and phase of the response of the digital filter `b` / `a` at `frequencies`, in units
/// of the Nyquist frequency: `scipy.signal.freqz(b, a, worN=frequencies, fs=2)`.
///
/// Within 1e-15 of the reference on `freqz`, relative to max(|h|, scale), and on 1,000 random
/// filters of up to 40 coefficients (finding 114, "Fix").
///
/// # Errors
///
/// If `a` is empty or starts with a number below 1e-15, or a frequency is outside [0, 1].
#[rustfmt::skip]
pub fn frequency_response(
    b: &[f64],
    a: &[f64],
    frequencies: &[f64],
) -> SignalResult<(Vec<f64>, Vec<f64>)> {
    if a.is_empty() || a[0].abs() < 1e-15 {
        return Err(SignalError::ValueError(
            "Invalid denominator coefficients".to_string(),
        ));
    }

    let mut magnitude = Vec::with_capacity(frequencies.len());
    let mut phase = Vec::with_capacity(frequencies.len());

    for &freq in frequencies {
        if !(0.0..=1.0).contains(&freq) {
            return Err(SignalError::ValueError(
                "Frequencies must be normalized between 0 and 1".to_string(),
            ));
        }

        let w = freq * std::f64::consts::PI;
        let h = evaluate_transfer_function(b, a, w);
        magnitude.push(h.norm());
        phase.push(h.arg());
    }

    Ok((magnitude, phase))
}

/// The poles of a filter with the denominator `a`, and whether all are inside the unit circle.
///
/// The poles are those of [`find_polynomial_roots`]; the verdict is right for 2,000 random
/// denominators of degrees 3 to 10 whose poles are 0.001 or more from the circle (finding 249,
/// "Fix").
///
/// # Errors
///
/// If `a` is empty or starts with a number below 1e-15, or as [`find_polynomial_roots`].
#[rustfmt::skip]
pub fn check_filter_stability(a: &[f64]) -> SignalResult<FilterStability> {
    if a.is_empty() || a[0].abs() < 1e-15 {
        return Err(SignalError::ValueError(
            "Invalid denominator coefficients".to_string(),
        ));
    }

    // Find the poles (roots of denominator polynomial)
    let poles = find_polynomial_roots(a)?;

    // Check if all poles are inside unit circle
    let mut is_stable = true;
    let mut max_magnitude: f64 = 0.0;
    let mut min_distance_to_unit_circle = f64::INFINITY;

    for &pole in &poles {
        let magnitude = pole.norm();
        max_magnitude = max_magnitude.max(magnitude);

        if magnitude >= 1.0 {
            is_stable = false;
        }

        let distance_to_unit_circle = 1.0 - magnitude;
        min_distance_to_unit_circle = min_distance_to_unit_circle.min(distance_to_unit_circle);
    }

    Ok(FilterStability {
        is_stable,
        poles,
        stability_margin: min_distance_to_unit_circle,
        max_pole_magnitude: max_magnitude,
    })
}

/// The zeros and poles of the filter `b` / `a`: [`find_polynomial_roots`] of both.
///
/// # Errors
///
/// If `a` is empty or starts with a number below 1e-15, or as [`find_polynomial_roots`].
#[rustfmt::skip]
pub fn find_poles_zeros(b: &[f64], a: &[f64]) -> SignalResult<(Vec<Complex64>, Vec<Complex64>)> {
    if a.is_empty() || a[0].abs() < 1e-15 {
        return Err(SignalError::ValueError(
            "Invalid denominator coefficients".to_string(),
        ));
    }

    let zeros = if b.is_empty() {
        Vec::new()
    } else {
        find_polynomial_roots(b)?
    };

    let poles = find_polynomial_roots(a)?;

    Ok((zeros, poles))
}
