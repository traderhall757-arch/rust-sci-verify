//! `scirs2_special`'s Lambert W function.

use scirs2_core::numeric::Complex64;
use scirs2_core::numeric::Zero;
use scirs2_special::{SpecialError, SpecialResult};
use std::f64::consts::{E, LN_2, PI};

#[rustfmt::skip]
const E_REST: f64 = 1.445_646_891_729_250_2e-16; // e - E
const EXPN1_INV: f64 = 1.0 / E; // 1/e
const TWO_PI: f64 = 2.0 * PI;
const MAX_ITERATIONS: usize = 100;

/// Lambert W function for real and complex arguments.
///
/// The Lambert W function W(z) is defined as the inverse function of w * exp(w).
/// In other words, the value of W(z) is such that z = W(z) * exp(W(z)) for any complex number z.
///
/// # Arguments
///
/// * `z` - Complex input argument
/// * `k` - Branch index (integer)
/// * `tol` - Tolerance for convergence (default = 1e-8)
///
/// # Returns
///
/// * `Complex64` - The value of W(z) on branch k
///
/// # Examples
///
/// ```
/// use scirs2_special::lambert_w;
/// use scirs2_core::numeric::Complex64;
///
/// let w = lambert_w(Complex64::new(1.0, 0.0), 0, 1e-8).unwrap();
/// assert!((w - Complex64::new(0.56714329040978384, 0.0)).norm() < 1e-10);
///
/// // Verify that w * exp(w) = z
/// let z = Complex64::new(1.0, 0.0);
/// let w_exp_w = w * w.exp();
/// assert!((w_exp_w - z).norm() < 1e-10);
/// ```
#[allow(dead_code)]
pub fn lambert_w(z: Complex64, k: i32, tol: f64) -> SpecialResult<Complex64> {
    if z.is_nan() {
        return Ok(Complex64::new(f64::NAN, f64::NAN));
    }

    // W_k(z) = ln z + 2πik - ln(ln z + 2πik) + ..., where the last term does not turn at infinity
    let turns = TWO_PI * f64::from(k);
    if z.is_infinite() {
        return Ok(Complex64::new(f64::INFINITY, z.im.atan2(z.re) + turns));
    }

    // Special case for z = 0
    if z.is_zero() {
        return Ok(if k == 0 {
            z
        } else {
            // All other branches have a logarithmic singularity at z = 0
            Complex64::new(f64::NEG_INFINITY, 0.0)
        });
    }

    // The branch point -1/e is that of W_0, of W_-1 on and above the real axis and of W_1 below it.
    let other = if z.im >= 0.0 { -1 } else { 1 };
    if (z + EXPN1_INV).norm() < 0.3 && (k == 0 || k == other) {
        return Ok(at_branch_point(z, k == 0, tol));
    }

    // W_-1 is real between -1/e and 0, where ln W + W = ln z holds instead of ln z - 2πi.
    let is_real = k == -1 && z.im == 0.0 && (-EXPN1_INV..0.0).contains(&z.re);
    let logarithm = if is_real {
        Complex64::new((-z.re).ln(), 0.0)
    } else {
        ln(z) + Complex64::new(0.0, turns)
    };

    if k == 0 && z.norm() < 10.0 {
        return Ok(principal(z, tol));
    }

    // Newton's method for w + ln w = ln z + 2πik (Corless and others, Adv. Comput. Math. 5 (1996) 329-359).
    // The imaginary part of W_k has the sign of k, and next to the negative axis so has the argument of w,
    // even where rounding takes w across.
    let ln_w = |w: Complex64| {
        let mut logarithm = ln(if is_real { -w } else { w });
        if f64::from(k) * logarithm.im < 0.0 {
            logarithm.im += TWO_PI * f64::from(k.signum());
        }
        logarithm
    };
    let mut w = logarithm - ln_w(logarithm);
    for _ in 0..MAX_ITERATIONS {
        let step = w * (w + ln_w(w) - logarithm) / (w + 1.0);
        w -= step;
        if is_small(step, w, tol) {
            break;
        }
    }
    Ok(w)
}

/// Whether a step of an iteration that doubles the number of right digits, or more, is the last one: the
/// error after it is about the square of its size.
#[rustfmt::skip]
fn is_small(step: Complex64, w: Complex64, tol: f64) -> bool {
    let size = step.norm();
    size.is_nan() || size <= tol.clamp(1e-15, 1e-8) * w.norm()
}

/// The logarithm of z, also where |z| overflows or has few digits
#[rustfmt::skip]
fn ln(z: Complex64) -> Complex64 {
    let largest = z.re.abs().max(z.im.abs());
    let power = if largest > 1e300 {
        -8.0
    } else if largest < 1e-290 {
        100.0
    } else {
        0.0
    };
    let scaled = z * f64::exp2(power);
    Complex64::new(scaled.norm().ln() - power * LN_2, z.im.atan2(z.re))
}

/// W_0(z) for |z| < 10 away from the branch point: Halley's method for w e^w = z, divided by e^w
#[rustfmt::skip]
fn principal(z: Complex64, tol: f64) -> Complex64 {
    // Winitzki's approximation (Lect. Notes Comput. Sci. 2667 (2003) 780-789) is within 20% off the cut.
    // Next to z = -1, where it fails, two terms of the asymptotic series are as good.
    let one = z + 1.0;
    let mut w = if z.re < -0.5 {
        let logarithm = ln(z);
        logarithm - ln(logarithm)
    } else {
        let logarithm = ln(one);
        logarithm * (Complex64::new(1.0, 0.0) - ln(logarithm + 1.0) / (logarithm + 2.0))
    };
    if z.norm() < 1e-3 {
        w = z - z * z;
    }
    for _ in 0..MAX_ITERATIONS {
        let residual = w - z * (-w).exp();
        let next = w + 1.0;
        let step = residual / (next - (next + 1.0) * residual / (next * 2.0));
        w -= step;
        if is_small(step, w, tol) {
            break;
        }
    }
    w
}

/// The two branches that meet at -1/e, for |z + 1/e| < 0.3: Newton's method for u = W + 1, which is small there, in
/// 1 + (u - 1) e^u = e z + 1. W_0 is the solution with Re u > 0 next to it.
#[rustfmt::skip]
fn at_branch_point(z: Complex64, principal: bool, tol: f64) -> Complex64 {
    // e z + 1 keeps its digits: e is the sum of two numbers, and the first sum is exact.
    let product = E * z.re;
    let rest = E.mul_add(z.re, -product) + E_REST * z.re;
    let distance = Complex64::new(product + 1.0 + rest, E.mul_add(z.im, E_REST * z.im));
    let p = (distance * 2.0).sqrt();
    let p = if principal { p } else { -p };
    // DLMF 4.13.6
    let mut u = p - p * p / 3.0 + p * p * p * (11.0 / 72.0);
    if u.is_zero() {
        return Complex64::new(-1.0, 0.0);
    }
    for _ in 0..MAX_ITERATIONS {
        let step = (one_plus(u) - distance) / (u * u.exp());
        u -= step;
        if is_small(step, u, tol) {
            break;
        }
    }
    u - 1.0
}

/// 1 + (u - 1) e^u = Σ (n - 1) u^n / n!, without cancellation for small u
#[rustfmt::skip]
fn one_plus(u: Complex64) -> Complex64 {
    if u.norm() > 1.0 {
        return (u - 1.0) * u.exp() + 1.0;
    }
    let mut term = u;
    let mut sum = Complex64::new(0.0, 0.0);
    for n in 2..20 {
        let n = f64::from(n);
        term = term * u / n;
        sum += term * (n - 1.0);
    }
    sum
}

/// Lambert W function for real arguments on the principal branch (k=0).
///
/// # Arguments
///
/// * `x` - Real input value
/// * `tol` - Tolerance for convergence (default = 1e-8)
///
/// # Returns
///
/// * Result containing the real value of W(x) or a complex value when the result is not real
#[rustfmt::skip]
pub fn lambert_w_real(x: f64, tol: f64) -> SpecialResult<f64> {
    let result = lambert_w(Complex64::new(x, 0.0), 0, tol)?;

    // For the principal branch (k=0), the result is real when x > -1/e
    if x > -EXPN1_INV && result.im.abs() < 1e-15 {
        Ok(result.re)
    } else {
        Err(SpecialError::DomainError(format!(
            "Lambert W function gives a complex result for x={x}"
        )))
    }
}
