//! `scirs2_special`'s logarithm of the gamma function of a complex argument.

use scirs2_core::numeric::Complex64;
use scirs2_special::gammaln;
use std::f64::consts::PI;

/// B_2k / (2k (2k − 1)), k = 1..8: Stirling series of log Γ.
#[rustfmt::skip]
const STIRLING_SERIES: [f64; 8] = [
    1.0 / 12.0,
    -1.0 / 360.0,
    1.0 / 1260.0,
    -1.0 / 1680.0,
    1.0 / 1188.0,
    -691.0 / 360_360.0,
    1.0 / 156.0,
    -3617.0 / 122_400.0,
];

/// |z| from which Stirling's series (8 terms, first omitted term < 2e-18) is
/// used for log Γ.
#[rustfmt::skip]
const STIRLING_RADIUS: f64 = 10.0;

/// Taylor coefficients of log Γ(2 + h) from h on: 1 − γ, then (−1)^k (ζ(k) − 1) / k (DLMF 5.7.3).
/// The next term is below 1e-17 of the sum for |h| ≤ 1/2.
#[rustfmt::skip]
const SERIES_AT_TWO: [f64; 28] = [
    0.42278433509846713,
    0.3224670334241132,
    -0.0673523010531981,
    0.020580808427784546,
    -0.007385551028673986,
    0.0028905103307415234,
    -0.001192753911703261,
    0.0005096695247430425,
    -0.00022315475845357939,
    9.945751278180853e-05,
    -4.492623673813314e-05,
    2.050721277567069e-05,
    -9.439488275268397e-06,
    4.374866789907488e-06,
    -2.039215753801366e-06,
    9.55141213040742e-07,
    -4.492469198764566e-07,
    2.1207184805554665e-07,
    -1.0043224823968099e-07,
    4.7698101693639804e-08,
    -2.2711094608943164e-08,
    1.0838659214896955e-08,
    -5.183475041970047e-09,
    2.4836745438024785e-09,
    -1.1921401405860912e-09,
    5.731367241678862e-10,
    -2.7595228851242334e-10,
    1.330476437424449e-10,
];

/// Is z a pole of Γ (0, −1, −2, ... on the real axis)?
#[rustfmt::skip]
fn is_pole(z: Complex64) -> bool {
    z.im == 0.0 && z.re <= 0.0 && z.re == z.re.floor()
}

/// Complex log gamma function with careful branch cut handling
///
/// Implements the principal branch of log Γ(z) (as SciPy `loggamma` and
/// mpmath `loggamma`): analytic on ℂ minus the non-positive real axis, with
/// Im log Γ(x + 0i) = −π⌈−x⌉ for negative non-integer x (the limit from the
/// upper half plane).
///
/// Algorithm: Stirling's series (8 terms) for |z| ≥ 10 after the upward
/// recurrence log Γ(z) = log Γ(z + n) − Σ log(z + k) for Re z ≥ 1/2; for
/// Re z < 1/2 the reflection formula log Γ(z) = ln π − L(z) − log Γ(1 − z)
/// with the branch-continuous L(z) = −iπz + ln(i/2) + log(1 − e^{2πiz})
/// (Im z ≥ 0; conjugate symmetry below the axis), the exponential evaluated
/// with an exactly reduced real part.  On the real axis the real part is the
/// real `gammaln`.
///
/// # Arguments
///
/// * `z` - Complex input value
///
/// # Returns
///
/// * Complex log gamma function value log(Γ(z))
#[rustfmt::skip]
pub fn loggamma_complex(z: Complex64) -> Complex64 {
    if z.re.is_nan() || z.im.is_nan() {
        return Complex64::new(f64::NAN, f64::NAN);
    }
    if is_pole(z) {
        return Complex64::new(f64::INFINITY, 0.0);
    }
    if z.im == 0.0 {
        // principal branch on the real axis (limit from above)
        let im = if z.re > 0.0 {
            0.0
        } else {
            -PI * (-z.re).ceil()
        };
        return Complex64::new(gammaln(z.re), im);
    }
    if z.im < 0.0 {
        return loggamma_upper(z.conj()).conj();
    }
    loggamma_upper(z)
}

/// Principal log Γ(z) for Im z > 0.
#[rustfmt::skip]
fn loggamma_upper(z: Complex64) -> Complex64 {
    if z.re < 0.5 {
        // log Γ(z) = ln π − L(z) − log Γ(1 − z), 1 − z in the lower half
        // plane with Re > 1/2 (no further reflection)
        let w = Complex64::new(1.0, 0.0) - z;
        let lg_w = loggamma_right(w.conj()).conj();
        return Complex64::new(PI.ln(), 0.0) - log_sin_pi_upper(z) - lg_w;
    }
    loggamma_right(z)
}

/// log Γ(2 + h) for |h| ≤ 1/2, which keeps its digits next to the zero at h = 0.
#[rustfmt::skip]
fn loggamma_at_two(h: Complex64) -> Complex64 {
    let mut acc = Complex64::new(0.0, 0.0);
    for &c in SERIES_AT_TWO.iter().rev() {
        acc = acc * h + c;
    }
    acc * h
}

/// log(1 + h) for |h| ≤ 1/2.
#[rustfmt::skip]
fn ln_1p_complex(h: Complex64) -> Complex64 {
    let modulus = (2.0 * h.re + h.norm_sqr()).ln_1p() / 2.0;
    Complex64::new(modulus, h.im.atan2(1.0 + h.re))
}

/// Principal log Γ(z) for Re z ≥ 1/2: a series next to 1 and 2, else upward recurrence, then Stirling.
#[rustfmt::skip]
fn loggamma_right(z: Complex64) -> Complex64 {
    let (from_one, from_two) = (z - 1.0, z - 2.0);
    if from_two.norm() <= 0.5 {
        return loggamma_at_two(from_two);
    }
    if from_one.norm() <= 0.5 {
        return loggamma_at_two(from_one) - ln_1p_complex(from_one);
    }
    // log Π (z + k) with Re(z + k) > 0: the principal logs add up to the
    // principal branch; the moduli are multiplied (one rounding per factor,
    // one logarithm) and the arguments summed
    let mut modulus = 1.0;
    let mut arg = 0.0;
    let mut w = z;
    while w.norm() < STIRLING_RADIUS {
        modulus *= w.norm();
        arg += w.im.atan2(w.re);
        w += Complex64::new(1.0, 0.0);
    }
    loggamma_stirling(w) - Complex64::new(modulus.ln(), arg)
}

/// Stirling's series for log Γ(z), |z| ≥ 10, Re z > 0.
#[rustfmt::skip]
fn loggamma_stirling(z: Complex64) -> Complex64 {
    let inv = Complex64::new(1.0, 0.0) / z;
    let inv2 = inv * inv;
    let mut acc = Complex64::new(0.0, 0.0);
    for &c in STIRLING_SERIES.iter().rev() {
        acc = acc * inv2 + Complex64::new(c, 0.0);
    }
    let half_ln_2pi = 0.918_938_533_204_672_8;
    (z - Complex64::new(0.5, 0.0)) * z.ln() - z + Complex64::new(half_ln_2pi, 0.0) + acc * inv
}

/// e^{2πi z} − 1 for Im z ≥ 0, with the real part of z reduced exactly
/// (period 1) and the cancellation near the integers avoided.
#[rustfmt::skip]
fn expm1_2pi_i(z: Complex64) -> Complex64 {
    let r = z.re - z.re.round(); // exact, in [−1/2, 1/2]
    let a = -2.0 * PI * z.im; // real part of u = 2πi(r + i y)
    let b = 2.0 * PI * r; // imaginary part of u
    let half = (0.5 * b).sin();
    let re = a.exp_m1() * b.cos() - 2.0 * half * half;
    let im = a.exp() * b.sin();
    Complex64::new(re, im)
}

/// A branch of log sin(πz) that is analytic on Im z ≥ 0 (z not an integer):
/// L(z) = −iπz + ln(i/2) + log(1 − e^{2πiz}).
#[rustfmt::skip]
fn log_sin_pi_upper(z: Complex64) -> Complex64 {
    let nearest = Complex64::new(z.re - z.re.round(), z.im);
    if nearest.norm() < 1e-290 {
        // 1 − e^{2πiz} = −2πi (z − n) next to an integer n, whose logarithm is split: the product
        // has few digits below the smallest normal number, and so has the modulus.
        let ln_modulus = (nearest * f64::exp2(100.0)).norm().ln() - 100.0 * std::f64::consts::LN_2;
        let ln_q = Complex64::new(
            ln_modulus + (2.0 * PI).ln(),
            nearest.im.atan2(nearest.re) - 0.5 * PI,
        );
        return Complex64::new(-std::f64::consts::LN_2, -PI * z.re + 0.5 * PI) + ln_q;
    }
    let q = -expm1_2pi_i(z); // 1 − e^{2πiz}, Re q ≥ 0
    Complex64::new(PI * z.im - std::f64::consts::LN_2, -PI * z.re + 0.5 * PI) + q.ln()
}
