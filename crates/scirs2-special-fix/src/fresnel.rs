//! `scirs2_special`'s Fresnel integrals of real arguments.

use crate::faddeeva::faddeeva;
use scirs2_core::numeric::Complex64;
use scirs2_special::{SpecialError, SpecialResult};
use std::f64::consts::PI;

/// Compute the Fresnel sine and cosine integrals.
///
/// # Definition
///
/// The Fresnel integrals are defined as:
///
/// S(x) = ∫_0_^x sin(πt²/2) dt
/// C(x) = ∫_0_^x cos(πt²/2) dt
///
/// # Arguments
///
/// * `x` - Real or complex argument
///
/// # Returns
///
/// * A tuple (S(x), C(x)) containing the values of the Fresnel sine and cosine integrals
#[rustfmt::skip]
pub fn fresnel(x: f64) -> SpecialResult<(f64, f64)> {
    if x.is_nan() {
        return Err(SpecialError::DomainError(
            "NaN input to fresnel".to_string(),
        ));
    }

    if x == 0.0 {
        return Ok((0.0, 0.0));
    }

    // The power series cancels more and more with a growing argument
    if x.abs() > 1.5 {
        Ok(fresnel_auxiliary(x))
    } else {
        Ok(fresnel_power_series(x))
    }
}

/// Fresnel integrals for |x| ≤ 1.5 by their power series (DLMF 7.6.4 and 7.6.6):
///   C(x) = x sum_{n=0}^inf (-t²)^n / ((2n)! (4n+1)) and
///   S(x) = x t sum_{n=0}^inf (-t²)^n / ((2n+1)! (4n+3)) with t = πx²/2
#[rustfmt::skip]
fn fresnel_power_series(x: f64) -> (f64, f64) {
    let t = PI / 2.0 * x * x;
    let (mut s, mut c) = (0.0, 0.0);
    // t^k / k! with the signs of the series; t is at most 3.6, so that 36 terms are enough
    let mut term = 1.0;
    for n in 0..18 {
        let n = f64::from(n);
        c += term / (4.0 * n + 1.0);
        term *= t / (2.0 * n + 1.0);
        s += term / (4.0 * n + 3.0);
        term *= -t / (2.0 * n + 2.0);
    }
    (x * s, x * c)
}

/// Fresnel integrals for |x| > 1.5 by the auxiliary functions f and g (DLMF 7.5.3 and 7.5.4):
///   S(x) = 1/2 - f(x) cos(πx²/2) - g(x) sin(πx²/2)
///   C(x) = 1/2 + f(x) sin(πx²/2) - g(x) cos(πx²/2)
/// with g(x) + i f(x) = (1 + i)/2 w((1 + i) √π x / 2) from the Faddeeva function w (DLMF 7.5.10)
#[rustfmt::skip]
fn fresnel_auxiliary(x: f64) -> (f64, f64) {
    let size = x.abs();
    let half = PI.sqrt() / 2.0 * size;
    let w = faddeeva(Complex64::new(half, half));
    let (g, f) = ((w.re - w.im) / 2.0, (w.re + w.im) / 2.0);
    // x² modulo 4, a period of the sine and the cosine, with the digits that x² loses when it is rounded
    let square = size * size;
    let rest = size.mul_add(size, -square);
    let (sin, cos) = if square.is_finite() {
        (PI / 2.0 * (square % 4.0 + rest % 4.0)).sin_cos()
    } else {
        // f and g are far below the last digit of 1/2.
        (0.0, 1.0)
    };
    let s = 0.5 - f * cos - g * sin;
    let c = 0.5 + f * sin - g * cos;
    (s.copysign(x), c.copysign(x))
}

/// Compute the Fresnel sine integral.
///
/// # Definition
///
/// The Fresnel sine integral is defined as:
///
/// S(x) = ∫_0_^x sin(πt²/2) dt
///
/// # Arguments
///
/// * `x` - Real argument
///
/// # Returns
///
/// * Value of the Fresnel sine integral S(x)
#[rustfmt::skip]
pub fn fresnels(x: f64) -> SpecialResult<f64> {
    let (s, _) = fresnel(x)?;
    Ok(s)
}

/// Compute the Fresnel cosine integral.
///
/// # Definition
///
/// The Fresnel cosine integral is defined as:
///
/// C(x) = ∫_0_^x cos(πt²/2) dt
///
/// # Arguments
///
/// * `x` - Real argument
///
/// # Returns
///
/// * Value of the Fresnel cosine integral C(x)
#[rustfmt::skip]
pub fn fresnelc(x: f64) -> SpecialResult<f64> {
    let (_, c) = fresnel(x)?;
    Ok(c)
}
