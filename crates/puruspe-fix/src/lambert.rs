//! The Lambert W function.

use crate::utils::polynomial;
use core::f64::consts::{E, LN_2, PI};
use num_complex::Complex64;

/// -1/e is `NEG_INV_E` + `NEG_INV_E_REST`, and e is `E` + `E_REST`
#[rustfmt::skip]
const NEG_INV_E: f64 = -0.36787944117144233;

#[rustfmt::skip]
const NEG_INV_E_REST: f64 = 1.2428753672788363e-17;

#[rustfmt::skip]
const E_REST: f64 = 1.4456468917292502e-16;

/// The principal branch of the Lambert W function, W_0, for real numbers.
///
/// # Arguments
///
/// * `x` - The input value (at least $-1/e$)
///
/// # Returns
///
/// The $w \ge -1$ with $w e^w = x$, and NaN for $x < -1/e$. The double next to $-1/e$,
/// -0.36787944117144233, is below it.
#[rustfmt::skip]
pub fn lambert_w0(x: f64) -> f64 {
    let distance = (x - NEG_INV_E) - NEG_INV_E_REST;
    if distance < 1e-3 {
        at_branch_point((2.0 * E * distance).sqrt())
    } else if x.abs() < 0.02 {
        x * polynomial(x, MACLAURIN)
    } else {
        lambert_w::lambert_w0(x)
    }
}

/// The secondary branch of the Lambert W function, W_-1, for real numbers.
///
/// # Arguments
///
/// * `x` - The input value (at least $-1/e$ and below 0)
///
/// # Returns
///
/// The $w \le -1$ with $w e^w = x$, and NaN for $x < -1/e$ and $x > 0$. The double next to
/// $-1/e$, -0.36787944117144233, is below it.
#[rustfmt::skip]
pub fn lambert_wm1(x: f64) -> f64 {
    let distance = (x - NEG_INV_E) - NEG_INV_E_REST;
    if distance < 1e-3 {
        at_branch_point(-(2.0 * E * distance).sqrt())
    } else {
        lambert_w::lambert_wm1(x)
    }
}

/// The same as [`lambert_w0`]. It used to have 24 bits of accuracy.
#[rustfmt::skip]
pub fn sp_lambert_w0(x: f64) -> f64 {
    lambert_w0(x)
}

/// The same as [`lambert_wm1`]. It used to have 24 bits of accuracy.
#[rustfmt::skip]
pub fn sp_lambert_wm1(x: f64) -> f64 {
    lambert_wm1(x)
}

/// W_0 for p = sqrt(2 (e x + 1)) and W_-1 for p = -sqrt(2 (e x + 1)), within 0.08 of 0, from
/// the series in p (DLMF 4.13.6)
#[rustfmt::skip]
fn at_branch_point(p: f64) -> f64 {
    polynomial(p, BRANCH_POINT)
}

/// The coefficients of `at_branch_point` for p^13 to p^0
#[rustfmt::skip]
const BRANCH_POINT: [f64; 14] = [
    0.0010262633205076071,
    -0.0015769303446867841,
    0.0024408779911439826,
    -0.0038112980348919993,
    0.006014543252956118,
    -0.009616892024299432,
    0.01563563253233392,
    -0.02598471487360376,
    0.044502314814814814,
    -0.07962962962962963,
    0.1527777777777778,
    -0.3333333333333333,
    1.0,
    -1.0,
];

/// (-n)^(n - 1) / n! for n = 14 to 1, the series of W_0(x) / x (DLMF 4.13.5)
#[rustfmt::skip]
const MACLAURIN: [f64; 14] = [
    -9104.500241158019,
    3741.4497029592385,
    -1551.1605194805195,
    649.7871723434745,
    -275.5731922398589,
    118.62522321428571,
    -52.01269841269841,
    23.343055555555555,
    -10.8,
    5.208333333333333,
    -2.6666666666666665,
    1.5,
    -1.0,
    1.0,
];

/// Branch k of the Lambert W function for complex numbers.
///
/// # Arguments
///
/// * `k` - The branch
/// * `z_re`, `z_im` - The real and the imaginary part of the input value z
///
/// # Returns
///
/// The real and the imaginary part of the w on branch k with $w e^w = z$, and NaN for both if z
/// is not finite
#[rustfmt::skip]
pub fn lambert_w(k: i32, z_re: f64, z_im: f64) -> (f64, f64) {
    let z = Complex64::new(z_re, z_im);
    if !(z_re.is_finite() && z_im.is_finite()) {
        return (f64::NAN, f64::NAN);
    }
    if z_re == 0.0 && z_im == 0.0 {
        let w = if k == 0 { 0.0 } else { f64::NEG_INFINITY };
        return (w, 0.0);
    }
    // The branch point -1/e belongs to W_0, to W_-1 on and above the real axis and to W_1 below
    let other = if z_im >= 0.0 { -1 } else { 1 };
    let w = if (z - NEG_INV_E).norm() < 0.3 && (k == 0 || k == other) {
        near_branch_point(z, k == 0)
    } else if k == 0 && z.norm() < 10.0 {
        principal(z)
    } else {
        from_logarithm(k, z)
    };
    (w.re, w.im)
}

/// Whether a step of an iteration that at least doubles the number of right digits is its last
#[rustfmt::skip]
fn is_last(step: Complex64, w: Complex64) -> bool {
    step.norm() <= 1e-9 * w.norm()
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

/// W_k(z) by Newton's method for w + ln w = ln z + 2 pi i k (Corless and others, Adv. Comput.
/// Math. 5 (1996) 329-359)
#[rustfmt::skip]
fn from_logarithm(k: i32, z: Complex64) -> Complex64 {
    let turn = 2.0 * PI;
    let branch = f64::from(k);
    // W_-1 is real between -1/e and 0, where w + ln(-w) = ln(-z)
    let is_real = k == -1 && z.im == 0.0 && (NEG_INV_E..0.0).contains(&z.re);
    let logarithm = if is_real {
        Complex64::new((-z.re).ln(), 0.0)
    } else {
        ln(z) + Complex64::new(0.0, turn * branch)
    };
    // The imaginary part of W_k has the sign of k, and so has the argument of w, even where
    // rounding takes w across the negative real axis.
    let ln_w = |w: Complex64| {
        let mut res = ln(if is_real { -w } else { w });
        if branch * res.im < 0.0 {
            res.im += turn * branch.signum();
        }
        res
    };
    let mut w = logarithm - ln_w(logarithm);
    for _ in 0..20 {
        let step = w * (w + ln_w(w) - logarithm) / (w + 1.0);
        w -= step;
        if is_last(step, w) {
            break;
        }
    }
    w
}

/// W_0(z) for |z| < 10 away from the branch point, by Halley's method for w = z e^-w
#[rustfmt::skip]
fn principal(z: Complex64) -> Complex64 {
    // Winitzki's approximation (Lect. Notes Comput. Sci. 2667 (2003) 780-789) is within 20% off
    // the branch cut. Next to z = -1, where it fails, two terms of the asymptotic series are as
    // good.
    let mut w = if z.re < -0.5 {
        let logarithm = ln(z);
        logarithm - ln(logarithm)
    } else if z.norm() < 1e-3 {
        z - z * z
    } else {
        let logarithm = ln(z + 1.0);
        logarithm * (Complex64::new(1.0, 0.0) - ln(logarithm + 1.0) / (logarithm + 2.0))
    };
    for _ in 0..20 {
        let residual = w - z * (-w).exp();
        let next = w + 1.0;
        let step = residual / (next - (next + 1.0) * residual / (next * 2.0));
        w -= step;
        if is_last(step, w) {
            break;
        }
    }
    w
}

/// The two branches that meet at -1/e, for |z + 1/e| < 0.3: Newton's method for u = W + 1, which
/// is small there, in 1 + (u - 1) e^u = e z + 1. W_0 is the solution with Re u > 0 next to it.
#[rustfmt::skip]
fn near_branch_point(z: Complex64, is_principal: bool) -> Complex64 {
    // e z + 1 keeps its digits: e is the sum of two numbers, and the first sum is exact.
    let product = E * z.re;
    let rest = E.mul_add(z.re, -product) + E_REST * z.re;
    let distance = Complex64::new(product + 1.0 + rest, E.mul_add(z.im, E_REST * z.im));
    let root = (distance * 2.0).sqrt();
    let p = if is_principal { root } else { -root };
    let mut u = p - p * p / 3.0 + p * p * p * (11.0 / 72.0);
    for _ in 0..20 {
        let step = (one_plus(u) - distance) / (u * u.exp());
        u -= step;
        if is_last(step, u) {
            break;
        }
    }
    u - 1.0
}

/// 1 + (u - 1) e^u, the sum of (n - 1) u^n / n!, without cancellation for small u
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
