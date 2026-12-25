//! `scirs2_signal::filter::iir` with the fix.

use scirs2_core::numeric::{Complex64, Zero};
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::filter::{
    FilterCoefficients, FilterType, bilinear_pole_transform, prewarp_frequency,
};

pub mod bessel;
pub mod butterworth;
pub mod chebyshev;

/// The digital filter of an analog lowpass prototype: `lp2lp_zpk`, `lp2hp_zpk`, `lp2bp_zpk` or
/// `lp2bs_zpk`, `bilinear_zpk` and `zpk2tf` of SciPy.
#[rustfmt::skip]
fn design_from_prototype(
    zeros: &[Complex64],
    poles: &[Complex64],
    gain: f64,
    filter_type: FilterType,
    edges: [f64; 2],
) -> SignalResult<FilterCoefficients> {
    let infinite_zeros = poles.len() - zeros.len();
    // Product of (s - root) over the roots. They are symmetric about the real axis, so it is real.
    let product =
        |s: f64, roots: &[Complex64]| roots.iter().map(|r| s - r).product::<Complex64>().re;
    // The gain of a filter turned upside down (highpass, bandstop): the prototype's gain at s = 0
    let gain_at_zero = || gain * product(0.0, zeros) / product(0.0, poles);

    let [low, high] = edges.map(prewarp_frequency);
    let center = (low * high).sqrt();
    // high - low, without its cancellation for a narrow band
    let [low_angle, high_angle] = edges.map(|edge| std::f64::consts::FRAC_PI_2 * edge);
    let width = 2.0 * (std::f64::consts::FRAC_PI_2 * (edges[1] - edges[0])).sin()
        / (low_angle.cos() * high_angle.cos());
    // The two solutions s of s + center^2 / s = 2 x; the larger one first, because their product
    // gives the other one without cancellation
    let split = |x: Complex64| {
        let root = (x * x - center * center).sqrt();
        let larger = if (x.conj() * root).re < 0.0 {
            x - root
        } else {
            x + root
        };
        [larger, center * center / larger]
    };

    let (mut zeros, poles, gain): (Vec<_>, Vec<_>, f64) = match filter_type {
        FilterType::Lowpass => (
            zeros.iter().map(|z| z * low).collect(),
            poles.iter().map(|p| p * low).collect(),
            gain * low.powi(infinite_zeros as i32),
        ),
        FilterType::Highpass => (
            zeros
                .iter()
                .map(|z| low / z)
                .chain(std::iter::repeat_n(Complex64::zero(), infinite_zeros))
                .collect(),
            poles.iter().map(|p| low / p).collect(),
            gain_at_zero(),
        ),
        FilterType::Bandpass => (
            zeros
                .iter()
                .flat_map(|z| split(z * width / 2.0))
                .chain(std::iter::repeat_n(Complex64::zero(), infinite_zeros))
                .collect(),
            poles.iter().flat_map(|p| split(p * width / 2.0)).collect(),
            gain * width.powi(infinite_zeros as i32),
        ),
        FilterType::Bandstop => (
            zeros
                .iter()
                .flat_map(|z| split(width / 2.0 / z))
                .chain(
                    (0..infinite_zeros)
                        .flat_map(|_| [Complex64::new(0.0, center), Complex64::new(0.0, -center)]),
                )
                .collect(),
            poles.iter().flat_map(|p| split(width / 2.0 / p)).collect(),
            gain_at_zero(),
        ),
    };

    // Bilinear transform z = (2 + s) / (2 - s), which moves s = infinity to z = -1
    let gain = gain * product(2.0, &zeros) / product(2.0, &poles);
    for zero in &mut zeros {
        *zero = bilinear_pole_transform(*zero);
    }
    zeros.resize(poles.len(), Complex64::new(-1.0, 0.0));
    let poles: Vec<_> = poles.into_iter().map(bilinear_pole_transform).collect();

    zpk_to_tf(&zeros, &poles, gain)
}

/// Zeros, poles and gain to b and a (the release's code).
#[rustfmt::skip]
fn zpk_to_tf(
    zeros: &[Complex64],
    poles: &[Complex64],
    gain: f64,
) -> SignalResult<FilterCoefficients> {
    // Build numerator polynomial from zeros
    let mut num_poly = vec![Complex64::new(1.0, 0.0)];
    for &zero in zeros {
        // Multiply polynomial by (z - zero)
        let mut new_poly = vec![Complex64::new(0.0, 0.0); num_poly.len() + 1];

        // Multiply by z (shift coefficients)
        for (i, &coeff) in num_poly.iter().enumerate() {
            new_poly[i] += coeff;
        }

        // Subtract zero times polynomial
        for (i, &coeff) in num_poly.iter().enumerate() {
            new_poly[i + 1] -= zero * coeff;
        }

        num_poly = new_poly;
    }

    // Build denominator polynomial from poles
    let mut den_poly = vec![Complex64::new(1.0, 0.0)];
    for &pole in poles {
        // Multiply polynomial by (z - pole)
        let mut new_poly = vec![Complex64::new(0.0, 0.0); den_poly.len() + 1];

        // Multiply by z (shift coefficients)
        for (i, &coeff) in den_poly.iter().enumerate() {
            new_poly[i] += coeff;
        }

        // Subtract pole times polynomial
        for (i, &coeff) in den_poly.iter().enumerate() {
            new_poly[i + 1] -= pole * coeff;
        }

        den_poly = new_poly;
    }

    // Apply gain to numerator
    for coeff in &mut num_poly {
        *coeff *= gain;
    }

    // Convert complex coefficients to real (should be real for proper filter design)
    let b: Vec<f64> = num_poly
        .iter()
        .map(|c| {
            if c.im.abs() > 1e-10 {
                eprintln!(
                    "Warning: Numerator coefficient has significant imaginary part: {}",
                    c.im
                );
            }
            c.re
        })
        .collect();

    let a: Vec<f64> = den_poly
        .iter()
        .map(|c| {
            if c.im.abs() > 1e-10 {
                eprintln!(
                    "Warning: Denominator coefficient has significant imaginary part: {}",
                    c.im
                );
            }
            c.re
        })
        .collect();

    // Ensure denominator is monic (leading coefficient = 1)
    if a.is_empty() || a[0].abs() < 1e-15 {
        return Err(SignalError::ValueError(
            "Invalid denominator polynomial".to_string(),
        ));
    }

    let a0 = a[0];
    let b_normalized: Vec<f64> = b.iter().map(|&coeff| coeff / a0).collect();
    let a_normalized: Vec<f64> = a.iter().map(|&coeff| coeff / a0).collect();

    Ok((b_normalized, a_normalized))
}
