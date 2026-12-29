//! `scirs2_special`'s modified Bessel function K0.

use scirs2_core::numeric::{Float, FromPrimitive};
use std::fmt::Debug;

/// Modified Bessel function of the second kind of order 0 with enhanced numerical stability.
///
/// K₀(x) is the solution to the differential equation:
/// x² d²y/dx² + x dy/dx - x² y = 0
///
/// This implementation provides improved handling of:
/// - Very large arguments (avoiding underflow)
/// - Near-zero arguments
/// - Consistent precision throughout the domain
///
/// # Arguments
///
/// * `x` - Input value (must be positive)
///
/// # Returns
///
/// * K₀(x) modified Bessel function value
#[rustfmt::skip]
pub fn k0<F: Float + FromPrimitive + Debug>(x: F) -> F {
    // K₀ is singular at x = 0
    if x <= F::zero() {
        return F::infinity();
    }

    let x_f64 = x.to_f64().unwrap_or(1.0);

    let result = if x_f64 <= 2.0 {
        k0_small(x_f64)
    } else {
        k0_integral(x_f64)
    };
    F::from(result).unwrap_or(F::infinity())
}

/// K₀(x) for x ≤ 2 by its power series (DLMF 10.31.2): Σ (H_k - ln(x/2) - γ) (x²/4)^k / k!²
#[rustfmt::skip]
fn k0_small(x: f64) -> f64 {
    /// ln 2 - γ
    const LN_2_MINUS_GAMMA: f64 = 0.115_931_515_658_412_45;
    // ln(x/2) would lose digits for the smallest x, whose half is rounded.
    let mut factor = LN_2_MINUS_GAMMA - x.ln();
    let mut term = 1.0;
    let mut sum = factor;
    for k in 1..=15 {
        let k = f64::from(k);
        term *= x * x / 4.0 / (k * k);
        factor += 1.0 / k;
        sum += factor * term;
    }
    sum
}

/// K₀(x) for x ≥ 2: DLMF 10.32.9 with s = sqrt(2x) sinh(t/2) is
/// e^(-x) sqrt(2/x) ∫ e^(-s²) / sqrt(1 + s²/(2x)) ds over s > 0, for which the trapezoidal rule with step h
/// is off by about e^(2x - 2π sqrt(2x)/h) at x = 2, and less above: 4e-17 for h = 0.3.
#[rustfmt::skip]
fn k0_integral(x: f64) -> f64 {
    const STEP: f64 = 0.3;
    /// e^(-s²) at the multiples of the step
    const WEIGHTS: [f64; 21] = [
        0.9139311852712282,
        0.697676326071031,
        0.4448580662229412,
        0.23692775868212176,
        0.10539922456186433,
        0.0391638950989871,
        0.012155178329914935,
        0.0031511115984444414,
        0.0006823280527563778,
        0.00012340980408667956,
        1.864374233151685e-05,
        2.3525752000097794e-06,
        2.479596018045032e-07,
        2.182957795125478e-08,
        1.6052280551856116e-09,
        9.859505575991516e-11,
        5.058252742843803e-12,
        2.1675688826189771e-13,
        7.758402075696056e-15,
        2.3195228302435696e-16,
        5.792312885394871e-18,
    ];
    let mut sum = 0.5;
    let mut s = 0.0;
    for weight in WEIGHTS {
        s += STEP;
        sum += weight / (1.0 + s * s / (2.0 * x)).sqrt();
    }
    // e^(-x) in two halves: for large x it has few digits, which the product need not lose.
    let half = (-0.5 * x).exp();
    half * (STEP * sum * (2.0 / x).sqrt()) * half
}
