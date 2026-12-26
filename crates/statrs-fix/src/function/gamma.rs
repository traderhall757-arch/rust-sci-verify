//! `digamma` with a Taylor series at its positive root and an exact
//! reflection (finding 031), the regularized incomplete gamma functions
//! `gamma_lr` and `gamma_ur` with the DiDonato-Morris prefactor and Temme's
//! uniform expansion (012 and 032), and `gamma` and `ln_gamma` (003, 030 and 150).

use crate::function::erf;
use core::f64::consts as f64_consts;
use statrs::consts;
use statrs::function::{evaluate, gamma::GammaFuncError};

/// The positive root of digamma, x0 = 1.46163214496836234126..., split
/// into the nearest double and the remainder.
#[rustfmt::skip]
const DIGAMMA_ROOT_HI: f64 = 1.4616321449683622;

#[rustfmt::skip]
const DIGAMMA_ROOT_LO: f64 = 9.549995429965697e-17;

/// Taylor coefficients of digamma(x0 + t) / t (DLMF 5.15.1, mpmath).
#[rustfmt::skip]
const DIGAMMA_ROOT_TAYLOR: [f64; 25] = [
    0.9676722454476212,
    -0.4427631689835921,
    0.258499760955651,
    -0.16394270544240652,
    0.10782405069126237,
    -0.07219956125645471,
    0.04880428816414311,
    -0.03316112647484736,
    0.022597648232218104,
    -0.01542476590494896,
    0.010538791616612175,
    -0.007204534386356869,
    0.004926781395729853,
    -0.003369801655439328,
    0.002305126326734928,
    -0.0015769367714301972,
    0.0010788252019162967,
    -0.0007380709389960052,
    0.000504953265834602,
    -0.0003454680251063077,
    0.00023635601564027053,
    -0.00016170622091974803,
    0.0001106337276874741,
    -7.569179582195066e-05,
    5.178575795222081e-05,
];

/// The digamma function, the derivative of ln Gamma: Algorithm AS 103
/// with a Taylor series around its positive root and the reflection
/// formula DLMF 5.5.4 for x < 0.
#[rustfmt::skip]
pub fn digamma(x: f64) -> f64 {
    let c = 12.0;
    let d1 = -0.57721566490153286;
    let d2 = 1.6449340668482264365;
    let s = 1e-6;
    let s3 = 1.0 / 12.0;
    let s4 = 1.0 / 120.0;
    let s5 = 1.0 / 252.0;
    let s6 = 1.0 / 240.0;
    let s7 = 1.0 / 132.0;

    if x == f64::NEG_INFINITY || x.is_nan() {
        return f64::NAN;
    }
    if x <= 0.0 && x.floor() == x {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        // cot(pi x) has period 1, so it is evaluated at the exact distance r
        // from the nearest integer: pi * x loses that distance for large |x|.
        let r = x - x.round();
        return digamma(1.0 - x) + f64_consts::PI / (-f64_consts::PI * r).tan();
    }
    if (x - DIGAMMA_ROOT_HI).abs() <= 0.25 {
        // The recurrence below subtracts terms of about 1 to get a result
        // near 0, which loses all relative accuracy close to the root.
        let t = (x - DIGAMMA_ROOT_HI) - DIGAMMA_ROOT_LO;
        return t * evaluate::polynomial(t, &DIGAMMA_ROOT_TAYLOR);
    }
    if x <= s {
        return d1 - 1.0 / x + d2 * x;
    }

    let mut result = 0.0;
    let mut z = x;
    while z < c {
        result -= 1.0 / z;
        z += 1.0;
    }

    if z >= c {
        let mut r = 1.0 / z;
        result += z.ln() - 0.5 * r;
        r *= r;

        result -= r * (s3 - r * (s4 - r * (s5 - r * (s6 - r * s7))));
    }
    result
}

/// Computes the lower incomplete regularized gamma function
/// `P(a,x) = 1 / Gamma(a) * int(exp(-t)t^(a-1), t=0..x) for real a > 0, x >= 0`
/// where `a` is the argument for the gamma function and `x` is the upper
/// integral limit.
///
/// # Remarks
///
/// Returns `f64::NAN` if either argument is `f64::NAN`. `P(a, 0) = 0` and
/// `P(a, +inf) = 1`.
///
/// # Panics
///
/// if `a` is not in `(0, +inf)` or `x` is less than zero
#[rustfmt::skip]
pub fn gamma_lr(a: f64, x: f64) -> f64 {
    checked_gamma_lr(a, x).unwrap()
}

/// Computes the lower incomplete regularized gamma function
/// `P(a,x) = 1 / Gamma(a) * int(exp(-t)t^(a-1), t=0..x) for real a > 0, x >= 0`
/// where `a` is the argument for the gamma function and `x` is the upper
/// integral limit.
///
/// # Remarks
///
/// Returns `f64::NAN` if either argument is `f64::NAN`. `P(a, 0) = 0` and
/// `P(a, +inf) = 1`.
///
/// The smaller of `P` and `Q = 1 - P` is computed directly: for `a >= 20`
/// and `|x - a| <= 0.4 a` by Temme's uniform asymptotic expansion (Temme,
/// SIAM J. Math. Anal. 10 (1979) 757-766; DLMF 8.12), otherwise by the
/// series DLMF 8.7.1 (`P`, for `x < a + 1`) or Legendre's continued
/// fraction DLMF 8.9.2 (`Q`). Both take the factor `x^a e^-x / Gamma(a)`
/// in the form of DiDonato and Morris (ACM TOMS 12 (1986) 377-393), which
/// avoids the cancellation of `a ln x - x - ln Gamma(a)` for large `a`.
///
/// # Errors
///
/// if `a` is not in `(0, +inf)` or `x` is less than zero
#[rustfmt::skip]
pub fn checked_gamma_lr(a: f64, x: f64) -> Result<f64, GammaFuncError> {
    if a.is_nan() || x.is_nan() {
        return Ok(f64::NAN);
    }
    if a <= 0.0 || a == f64::INFINITY {
        return Err(GammaFuncError::AInvalid);
    }
    if x < 0.0 {
        return Err(GammaFuncError::XInvalid);
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    if x == f64::INFINITY {
        return Ok(1.0);
    }
    if use_temme(a, x) {
        let tail = gamma_temme(a, x);
        return Ok(if x < a { tail } else { 1.0 - tail });
    }
    if x < a + 1.0 {
        Ok(gamma_series(a, x))
    } else {
        Ok(1.0 - gamma_cf(a, x))
    }
}

/// Computes the upper incomplete regularized gamma function
/// `Q(a,x) = 1 / Gamma(a) * int(exp(-t)t^(a-1), t=x..inf) for a > 0, x >= 0`
/// where `a` is the argument for the gamma function and
/// `x` is the lower integral limit.
///
/// # Remarks
///
/// Returns `f64::NAN` if either argument is `f64::NAN`. `Q(a, 0) = 1` and
/// `Q(a, +inf) = 0`.
///
/// # Panics
///
/// if `a` is not in `(0, +inf)` or `x` is less than zero
#[rustfmt::skip]
pub fn gamma_ur(a: f64, x: f64) -> f64 {
    checked_gamma_ur(a, x).unwrap()
}

/// Computes the upper incomplete regularized gamma function
/// `Q(a,x) = 1 / Gamma(a) * int(exp(-t)t^(a-1), t=x..inf) for a > 0, x >= 0`
/// where `a` is the argument for the gamma function and
/// `x` is the lower integral limit.
///
/// # Remarks
///
/// Returns `f64::NAN` if either argument is `f64::NAN`. `Q(a, 0) = 1` and
/// `Q(a, +inf) = 0`. The smaller of `P` and `Q` is computed directly and
/// the other as one minus it; see [`checked_gamma_lr`] for the methods.
///
/// # Errors
///
/// if `a` is not in `(0, +inf)` or `x` is less than zero
#[rustfmt::skip]
pub fn checked_gamma_ur(a: f64, x: f64) -> Result<f64, GammaFuncError> {
    if a.is_nan() || x.is_nan() {
        return Ok(f64::NAN);
    }
    if a <= 0.0 || a == f64::INFINITY {
        return Err(GammaFuncError::AInvalid);
    }
    if x < 0.0 {
        return Err(GammaFuncError::XInvalid);
    }
    if x == 0.0 {
        return Ok(1.0);
    }
    if x == f64::INFINITY {
        return Ok(0.0);
    }
    if use_temme(a, x) {
        let tail = gamma_temme(a, x);
        return Ok(if x < a { 1.0 - tail } else { tail });
    }
    if x < a + 1.0 {
        if a < 0.5 {
            Ok(gamma_ur_small_a(a, x))
        } else {
            Ok(1.0 - gamma_series(a, x))
        }
    } else {
        Ok(gamma_cf(a, x))
    }
}

/// `P(a, x)` from the series DLMF 8.7.1,
/// `P(a, x) = x^a e^-x / Gamma(a) sum_n x^n / (a (a + 1) ... (a + n))`,
/// for `0 < x < a + 1`, where its terms decrease from the start.
#[rustfmt::skip]
fn gamma_series(a: f64, x: f64) -> f64 {
    gamma_series_sum(a, x) * gamma_power_terms(a, x)
}

/// The sum of the series in `gamma_series` without its factor
/// `x^a e^-x / Gamma(a)`, for `0 < x < a + 1`.
#[rustfmt::skip]
fn gamma_series_sum(a: f64, x: f64) -> f64 {
    let mut ap = a;
    let mut term = 1.0 / a;
    let mut sum = term;
    for _ in 0..10_000 {
        ap += 1.0;
        term *= x / ap;
        sum += term;
        if term < sum * f64::EPSILON {
            break;
        }
    }
    sum
}

/// `Q(a, x)` from Legendre's continued fraction DLMF 8.9.2 (in its even
/// form) for `x >= a + 1`.
#[rustfmt::skip]
fn gamma_cf(a: f64, x: f64) -> f64 {
    gamma_cf_sum(a, x) * gamma_power_terms(a, x)
}

/// The continued fraction of [`gamma_cf`] without its factor, evaluated by the
/// modified Lentz method (Thompson and Barnett, J. Comput. Phys. 64 (1986)
/// 490-509).
#[rustfmt::skip]
fn gamma_cf_sum(a: f64, x: f64) -> f64 {
    let tiny = f64::MIN_POSITIVE / f64::EPSILON;
    let mut b = x + 1.0 - a;
    let mut c = 1.0 / tiny;
    let mut d = 1.0 / b;
    let mut h = d;
    for i in 1..10_000 {
        let an = -f64::from(i) * (f64::from(i) - a);
        b += 2.0;
        d = an * d + b;
        if d.abs() < tiny {
            d = tiny;
        }
        c = b + an / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < f64::EPSILON {
            break;
        }
    }
    h
}

/// `Q(a, x)` for `0 < a < 1/2` and `0 < x < a + 1`, where `P(a, x)` can be
/// close to 1, so `1 - P` would lose about `eps / Q`. From the series of
/// `P` (DLMF 8.7.1 with 8.2.1),
/// `Q = 1 - x^a / Gamma(1 + a) - x^a / Gamma(1 + a) a sum_(n>=1) (-x)^n / (n! (a + n))`,
/// with `1 - x^a / Gamma(1 + a) = -expm1(a ln x - ln Gamma(1 + a))`; both
/// parts are of the size of `Q`, as in DiDonato and Morris (1986).
#[rustfmt::skip]
fn gamma_ur_small_a(a: f64, x: f64) -> f64 {
    let l = a * x.ln() - (ln_gamma_near_two(a) - a.ln_1p());
    let mut term = 1.0;
    let mut sum = 0.0;
    for n in 1..100 {
        term *= -x / f64::from(n);
        let t = term / (a + f64::from(n));
        sum += t;
        if t.abs() < sum.abs() * f64::EPSILON {
            break;
        }
    }
    -l.exp_m1() - l.exp() * a * sum
}

/// `x^a e^-x / Gamma(a)` for `a > 0` and `0 < x < inf`.
///
/// `exp(a ln x - x - ln Gamma(a))` rounds terms far larger than their sum
/// (about 1.3e7 at `a = 1e6`), and the exponential turns that absolute
/// error into a relative one. With `d = x - a` the value equals
/// `R(a) exp(-a g(d / a))`, where `R(a) = a^a e^-a / Gamma(a)` (see
/// `rgamma_scaled`) and `g(t) = t - ln(1 + t) >= 0`, so every term is of
/// the size of the result's logarithm (DiDonato and Morris, ACM TOMS 12
/// (1986) 377-393, with their RLOG1 = g). `d` is exact where the series
/// for `g` is used (`a / 2 <= x <= 2 a`, Sterbenz's lemma); elsewhere
/// `a g(d / a)` is at least `0.19 |d|`, and `ln(x / a)` is formed from `x`
/// and `a`. `R(a)` enters through its logarithm, so the result underflows
/// only where it must, gradually to a subnormal number.
#[rustfmt::skip]
pub(crate) fn gamma_power_terms(a: f64, x: f64) -> f64 {
    gamma_power_terms_ln(a, x).exp()
}

/// The logarithm of `gamma_power_terms`, finite where the value underflows.
#[rustfmt::skip]
fn gamma_power_terms_ln(a: f64, x: f64) -> f64 {
    let d = x - a;
    let e = rlog1_scaled(a, d, (x / a).ln());
    rgamma_scaled(a).ln() - e
}

/// Tail probabilities below this go through their logarithms in
/// `gamma_tail_inv`.
#[rustfmt::skip]
const GAMMA_INV_TINY: f64 = 1e-290;

/// The inverse of `gamma_lr` in `x` (fix 0005): the smaller tail, through
/// `gamma_tail_inv`.
#[rustfmt::skip]
pub(crate) fn gamma_lr_inv(a: f64, p: f64) -> f64 {
    if p < 0.5 {
        gamma_tail_inv(a, true, p)
    } else {
        gamma_tail_inv(a, false, 1.0 - p)
    }
}

/// The root of `P(a, x) = target` (`lower`) or `Q(a, x) = target` for
/// `target <= 1/2` (split out of `gamma_lr_inv` in fix 0006, for the beta
/// root's gamma limit): Newton's method on the logarithm of the tail in
/// `ln x`, with a bracket, bisection and an ulp-sized stop, down to the
/// smallest subnormal target (findings 013 and 022 for the earlier solver;
/// the method of the puruspe fix, part 59).
#[rustfmt::skip]
pub(crate) fn gamma_tail_inv(a: f64, lower: bool, target: f64) -> f64 {
    const MAX_ITERATIONS: usize = 200;
    const MAX_STEP: f64 = 16.0;
    let ln_target = target.ln();
    let mut x = gamma_lr_inv_start(a, lower, ln_target);
    let mut lo = 0.0;
    let mut hi = f64::INFINITY;
    let mut last = f64::INFINITY;
    for _ in 0..MAX_ITERATIONS {
        let (t, ln_t) = gamma_tail_and_ln(a, x, lower);
        let mut g = if t >= GAMMA_INV_TINY && target >= GAMMA_INV_TINY {
            (t / target).ln()
        } else {
            ln_t - ln_target
        };
        if !lower {
            g = -g;
        }
        if g == 0.0 {
            return x;
        } else if g > 0.0 {
            hi = x;
        } else {
            lo = x;
        }
        // The derivative in u: x^a e^-x / Gamma(a) divided by the tail.
        let dg = (gamma_power_terms_ln(a, x) - ln_t).exp();
        let mut du = -g / dg;
        // A NaN step (infinity over infinity) is bounded too.
        if du.is_nan() || du.abs() > MAX_STEP {
            du = if g > 0.0 { -MAX_STEP } else { MAX_STEP };
        }
        let mut next = x * du.exp();
        if !(next > lo && next < hi) {
            // With no bracket on one side the step can only have
            // underflowed to 0 or overflowed: the root rounds to that.
            if lo == 0.0 || hi == f64::INFINITY {
                return next;
            }
            next = lo.sqrt() * hi.sqrt();
            if !(next > lo && next < hi) {
                return x;
            }
            du = f64::INFINITY;
        }
        if du.abs() <= f64::EPSILON || (du.abs() < 1e-8 && du.abs() > 0.5 * last) {
            return next;
        }
        last = du.abs();
        x = next;
    }
    x
}

/// The tail `P(a, x)` (`lower`) or `Q(a, x)`, and its logarithm. Where the
/// tail is below `GAMMA_INV_TINY` (`x` well below `a` for `P`, so
/// `x < a + 1`, and well above it for `Q`) the logarithm is taken from the
/// method's own form, finite where the tail is subnormal or underflows to 0:
/// Temme's expansion in its region (see `gamma_temme_tail_ln`), elsewhere the
/// logarithm of the series or the continued fraction plus its factor's.
#[rustfmt::skip]
fn gamma_tail_and_ln(a: f64, x: f64, lower: bool) -> (f64, f64) {
    let t = if lower {
        gamma_lr(a, x)
    } else {
        gamma_ur(a, x)
    };
    if t < GAMMA_INV_TINY {
        let ln_t = if use_temme(a, x) {
            gamma_temme_tail_ln(a, x)
        } else {
            let sum = if lower {
                gamma_series_sum(a, x)
            } else {
                gamma_cf_sum(a, x)
            };
            gamma_power_terms_ln(a, x) + sum.ln()
        };
        (t, ln_t)
    } else {
        (t, t.ln())
    }
}

/// The starting value of `gamma_lr_inv` (Wilson-Hilferty with A&S 26.2.22
/// for `a > 1`, the leading terms of DLMF 8.7.1 and 8.11.2 for `a <= 1`).
#[rustfmt::skip]
fn gamma_lr_inv_start(a: f64, lower: bool, ln_target: f64) -> f64 {
    let bound = if lower {
        ((ln_target + ln_gamma(a + 1.0)) / a).exp()
    } else {
        0.0
    };
    let x = if a > 1.0 {
        let t = (-2.0 * ln_target).sqrt();
        let z = t - (2.30753 + 0.27061 * t) / (1.0 + t * (0.99229 + 0.04481 * t));
        let z = if lower { -z } else { z };
        a * (1.0 - 1.0 / (9.0 * a) + z / (3.0 * a.sqrt())).powi(3)
    } else if lower {
        bound
    } else {
        -(ln_target + ln_gamma(a))
    };
    let x = x.max(bound);
    if x > 0.0 && x < f64::INFINITY { x } else { 1.0 }
}

/// `n g(t)` with `t = d / n > -1` and `g(t) = t - ln(1 + t)`, given
/// `l = ln(1 + t)`. For `-1/2 <= t <= 1` from the series in
/// `rlog1_near_zero`. Elsewhere `g(t)` is at least `0.19 |t|`, so
/// `d - n l` loses at most a few ulps.
#[rustfmt::skip]
pub(crate) fn rlog1_scaled(n: f64, d: f64, l: f64) -> f64 {
    if d >= -0.5 * n && d <= n {
        rlog1_near_zero(n, d)
    } else {
        d - n * l
    }
}

/// `n g(d / n)` for `-1/2 <= d / n <= 1`, with `g(t) = t - ln(1 + t)`.
/// With `s = t / (2 + t)`, so `|s| <= 1/3`, `ln(1 + t) = 2 atanh(s)` (DLMF
/// 4.37.24 with 4.6.1) and `t = 2 s / (1 - s)` give
/// `g(t) = 2 s^2 sum_k s^(2k) (1 + s (2k + 2) / (2k + 3))`, summed to 18
/// terms (the rest is below 1e-17 relative). The terms do not cancel, so
/// the relative error is a few ulps.
#[rustfmt::skip]
pub(crate) fn rlog1_near_zero(n: f64, d: f64) -> f64 {
    let s = d / (2.0 * n + d);
    let s2 = s * s;
    let mut sum = 0.0;
    for k in (0..18).rev() {
        let k2 = 2.0 * f64::from(k);
        sum = sum * s2 + (1.0 + s * (k2 + 2.0) / (k2 + 3.0));
    }
    // For n near the largest double (a beta shape near 1.7e308) 2 n + d
    // overflows and s is 0: n s^2 keeps the result 0, not NaN. The true
    // value is then below 1e-130 wherever the beta prefactor does not
    // underflow (the smaller shape's term is the larger, and is below 745).
    2.0 * (n * s2) * sum
}

/// `z^z e^-z / Gamma(z)` for `z > 0`, without forming `z^z` or `Gamma(z)`.
/// By Stirling's formula it equals `sqrt(z / (2 pi)) exp(-mu(z))`, where
/// `mu` is the remainder of Stirling's series (DLMF 5.11.1); that form is
/// used for `z >= 10`. Below, the exponent `z ln z - z - ln Gamma(z)` is
/// small, and for `z < 1/2` the factor `1 / Gamma(z) = z / Gamma(1 + z)`
/// is taken out of it.
#[rustfmt::skip]
pub(crate) fn rgamma_scaled(z: f64) -> f64 {
    if z >= 10.0 {
        (z / (2.0 * f64_consts::PI)).sqrt() * (-ln_gamma_stirling_rest(z)).exp()
    } else if z >= 0.5 {
        (z * z.ln() - z - ln_gamma_below_ten(z)).exp()
    } else {
        // ln Gamma(1 + z) = ln Gamma(2 + z) - ln(1 + z).
        z * (z * z.ln() - z - (ln_gamma_near_two(z) - z.ln_1p())).exp()
    }
}

/// `ln Gamma(z)` for `1/2 <= z < 10`: the series DLMF 5.7.3 for
/// `ln Gamma(2 + t)`, after the recurrence `Gamma(z + 1) = z Gamma(z)`
/// (DLMF 5.5.1) with exact shifts. Within 2 ulps of the true value.
#[rustfmt::skip]
fn ln_gamma_below_ten(z: f64) -> f64 {
    if z < 1.5 {
        // z - 1 is exact (Sterbenz's lemma).
        let t = z - 1.0;
        return ln_gamma_near_two(t) - t.ln_1p();
    }
    let (t, p) = shift_to_two(z);
    ln_gamma_near_two(t) + p.ln()
}

/// `ln Gamma(2 + t)` for `-1/2 <= t <= 1/2` from its Taylor series (DLMF
/// 5.7.3 with `ln Gamma(2 + t) = ln(1 + t) + ln Gamma(1 + t)`).
///
/// `ln_gamma_below_ten`, `gamma_below_ten` and `ln_gamma` reach their other
/// arguments from here, with the recurrence, whose shifts are exact. It is 0 at
/// `t = 0`, so `ln_gamma` keeps its relative accuracy next to its zeros 1 and 2,
/// where the sums of logarithms that statrs had cancel to noise. It takes 28
/// terms, the last of them below 1e-17 of the first at the ends of the range,
/// where the series converges most slowly.
#[rustfmt::skip]
pub(crate) fn ln_gamma_near_two(t: f64) -> f64 {
    let mut s = 0.0;
    for &c in LN_GAMMA_NEAR_TWO.iter().rev() {
        s = s * t + c;
    }
    s * t
}

/// The remainder of Stirling's series for `z >= 10` (DLMF 5.11.1),
/// `ln Gamma(z) - (z - 1/2) ln z + z - ln(2 pi) / 2
/// = sum_k B_2k / (2k (2k - 1) z^(2k - 1))`, with 8 terms: for `z >= 10`
/// the first omitted term is below 2e-18.
#[rustfmt::skip]
pub(crate) fn ln_gamma_stirling_rest(z: f64) -> f64 {
    let w = 1.0 / (z * z);
    let mut s = 0.0;
    for &c in LN_GAMMA_STIRLING.iter().rev() {
        s = s * w + c;
    }
    s / z
}

/// Whether `gamma_temme` is used: `a >= 20` and `|x - a| <= 0.4 a`. Near
/// the mean the series and the continued fraction need of the order of
/// `sqrt(a)` terms; outside this region they converge in fewer than 100.
#[rustfmt::skip]
fn use_temme(a: f64, x: f64) -> bool {
    a >= 20.0 && (x - a).abs() <= 0.4 * a
}

/// The smaller of `P(a, x)` and `Q(a, x)` (`P` for `x < a`, `Q` otherwise)
/// for `a >= 20` and `|x - a| <= 0.4 a`, from Temme's uniform asymptotic
/// expansion (Temme, "The asymptotic expansion of the incomplete gamma
/// functions", SIAM J. Math. Anal. 10 (1979) 757-766; DLMF 8.12.3, 8.12.4
/// and 8.12.8 to 8.12.10):
/// `Q = erfc(eta sqrt(a / 2)) / 2 + R`, `P = erfc(-eta sqrt(a / 2)) / 2 - R`,
/// `R = exp(-a eta^2 / 2) / sqrt(2 pi a) sum_k c_k(eta) a^-k`, where
/// `eta^2 / 2 = g((x - a) / a)` with `g(t) = t - ln(1 + t)` and `eta` has
/// the sign of `x - a`. `a eta^2 / 2` is formed from the exact `x - a`
/// (Sterbenz's lemma). `TEMME` holds the Taylor coefficients in `eta` of
/// `c_0` to `c_11`, exact rationals from the recurrence DLMF 8.12.9-8.12.10
/// rounded to double; 12 rows of 19 terms leave a truncation below 1e-17
/// of `R` here (`|eta| <= 0.471`, `a >= 20`).
#[rustfmt::skip]
fn gamma_temme(a: f64, x: f64) -> f64 {
    let d = x - a;
    let half_eta2_a = rlog1_near_zero(a, d);
    let eta = (2.0 * half_eta2_a / a).sqrt().copysign(d);
    let r = (-half_eta2_a).exp() / (2.0 * f64_consts::PI * a).sqrt() * temme_sum(a, eta);
    // erfc(y) is exp(-y * y) times a smooth factor, with y * y formed from
    // the rounded y = sqrt(a eta^2 / 2): exp(y * y - a eta^2 / 2) (an exact
    // difference of close numbers) puts back the exponent itself.
    let y = half_eta2_a.sqrt();
    let half_erfc = 0.5 * erf::erfc(y) * (y * y - half_eta2_a).exp();
    if d < 0.0 {
        half_erfc - r
    } else {
        half_erfc + r
    }
}

/// The sum `sum_k c_k(eta) a^-k` of `gamma_temme`, from the rows of `TEMME`.
#[rustfmt::skip]
fn temme_sum(a: f64, eta: f64) -> f64 {
    let mut sum = 0.0;
    for row in TEMME.iter().rev() {
        let mut ck = 0.0;
        for &coef in row.iter().rev() {
            ck = ck * eta + coef;
        }
        sum = sum / a + ck;
    }
    sum
}

/// The logarithm of the smaller tail from `gamma_temme`'s expansion, `P(a, x)`
/// for `x < a` and `Q(a, x)` above, in its region where that tail is below
/// `GAMMA_INV_TINY` and may underflow. With `y^2 = a eta^2 / 2` and
/// `erfc(y) = exp(-y^2) erfcx(y)`,
/// `P = exp(-y^2) (erfcx(y) / 2 - sum_k c_k(eta) a^-k / sqrt(2 pi a))`,
/// two positive parts (`c_0 < 0`), and `Q` is the same with a plus sign. There
/// `y > 17` (for `P` the second part is at least `exp(-y^2) / (8 sqrt(a))` and
/// `a < 2^1024`; `Q` is at least `exp(-y^2) erfcx(y) / 4`), so
/// `erfcx(y) = sum_m (-1)^m (2m - 1)!! / (2 y^2)^m / (y sqrt(pi))` (DLMF
/// 7.12.1), whose remainder is below its first omitted term (DLMF 7.12(i));
/// with 8 terms that is below 1e-16 of the sum. The series in
/// `gamma_series` would need of the order of `sqrt(a)` terms here.
#[rustfmt::skip]
fn gamma_temme_tail_ln(a: f64, x: f64) -> f64 {
    let d = x - a;
    let half_eta2_a = rlog1_near_zero(a, d);
    let eta = (2.0 * half_eta2_a / a).sqrt().copysign(d);
    let w = 0.5 / half_eta2_a;
    let mut term = 1.0;
    let mut erfcx = 1.0;
    for m in 1..8 {
        term *= -f64::from(2 * m - 1) * w;
        erfcx += term;
    }
    erfcx /= (half_eta2_a * f64_consts::PI).sqrt();
    let rest = temme_sum(a, eta) / (2.0 * f64_consts::PI * a).sqrt();
    let sum = if d < 0.0 {
        0.5 * erfcx - rest
    } else {
        0.5 * erfcx + rest
    };
    sum.ln() - half_eta2_a
}

/// Taylor coefficients of `ln Gamma(2 + t)` (DLMF 5.7.3): `1 - gamma` and
/// `(-1)^k (zeta(k) - 1) / k` for `k = 2..28`, computed with mpmath.
#[rustfmt::skip]
pub(crate) const LN_GAMMA_NEAR_TWO: [f64; 28] = [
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

/// `B_2k / (2k (2k - 1))` for `k = 1..8` (DLMF 5.11.1, Bernoulli numbers
/// from DLMF 24.2).
#[rustfmt::skip]
const LN_GAMMA_STIRLING: [f64; 8] = [
    0.08333333333333333,
    -0.002777777777777778,
    0.0007936507936507937,
    -0.0005952380952380953,
    0.0008417508417508417,
    -0.0019175269175269176,
    0.00641025641025641,
    -0.029550653594771242,
];

/// Taylor coefficients in `eta` of Temme's `c_0(eta)` to `c_11(eta)` (DLMF
/// 8.12.8-8.12.10), one row per `k`: exact rationals rounded to double.
#[rustfmt::skip]
const TEMME: [[f64; 19]; 12] = [
    [
        -0.3333333333333333,
        0.08333333333333333,
        -0.014814814814814815,
        0.0011574074074074073,
        0.0003527336860670194,
        -0.0001787551440329218,
        3.919263178522438e-05,
        -2.185448510679992e-06,
        -1.85406221071516e-06,
        8.296711340953087e-07,
        -1.7665952736826078e-07,
        6.707853543401498e-09,
        1.0261809784240309e-08,
        -4.382036018453353e-09,
        9.14769958223679e-10,
        -2.5514193994946248e-11,
        -5.830772132550426e-11,
        2.4361948020667415e-11,
        -5.0276692801141755e-12,
    ],
    [
        -0.001851851851851852,
        -0.003472222222222222,
        0.0026455026455026454,
        -0.0009902263374485596,
        0.00020576131687242798,
        -4.018775720164609e-07,
        -1.8098550334489977e-05,
        7.64916091608111e-06,
        -1.6120900894563446e-06,
        4.647127802807434e-09,
        1.378633446915721e-07,
        -5.752545603517705e-08,
        1.1951628599778148e-08,
        -1.7543241719747647e-11,
        -1.0091543710600413e-09,
        4.162792991842583e-10,
        -8.56390702649298e-11,
        6.067215101604758e-14,
        7.1624989648114856e-12,
    ],
    [
        0.004133597883597883,
        -0.0026813271604938273,
        0.0007716049382716049,
        2.0093878600823047e-06,
        -0.0001073665322636516,
        5.2923448829120125e-05,
        -1.2760635188618728e-05,
        3.423578734096138e-08,
        1.3721957309062934e-06,
        -6.298992138380055e-07,
        1.4280614206064242e-07,
        -2.0477098421990866e-10,
        -1.409252991086752e-08,
        6.228974084922022e-09,
        -1.3670488396617114e-09,
        9.428356159014678e-13,
        1.2872252400089318e-10,
        -5.5645956134363323e-11,
        1.197593554636698e-11,
    ],
    [
        0.0006494341563786008,
        0.00022947209362139917,
        -0.0004691894943952557,
        0.00026772063206283885,
        -7.561801671883977e-05,
        -2.396505113867297e-07,
        1.1082654115347302e-05,
        -5.6749528269915965e-06,
        1.4230900732435883e-06,
        -2.7861080291528143e-11,
        -1.6958404091930278e-07,
        8.099464905388083e-08,
        -1.9111168485973655e-08,
        2.3928620439808118e-12,
        2.0620131815488797e-09,
        -9.460496661855133e-10,
        2.1541049775774907e-10,
        -1.388823336813903e-14,
        -2.1894761681963938e-11,
    ],
    [
        -0.0008618882909167117,
        0.0007840392217200666,
        -0.0002990724803031902,
        -1.4638452578843418e-06,
        6.641498215465122e-05,
        -3.968365047179435e-05,
        1.1375726970678419e-05,
        2.507497226237533e-10,
        -1.6954149536558305e-06,
        8.907507532205309e-07,
        -2.292934834000805e-07,
        2.956794137544049e-11,
        2.8865829742708783e-08,
        -1.4189739437803219e-08,
        3.4463580499464896e-09,
        -2.3024517174528067e-13,
        -3.9409233028046403e-10,
        1.86023389685045e-10,
        -4.356323005056618e-11,
    ],
    [
        -0.00033679855336635813,
        -6.972813758365857e-05,
        0.0002772753244959392,
        -0.00019932570516188847,
        6.797780477937208e-05,
        1.419062920643967e-07,
        -1.3594048189768693e-05,
        8.018470256334202e-06,
        -2.291481176508095e-06,
        -3.252473551298454e-10,
        3.4652846491085265e-07,
        -1.8447187191171344e-07,
        4.8240967037894184e-08,
        -1.7989466721743514e-14,
        -6.306194500013523e-09,
        3.162417628774568e-09,
        -7.840924253697429e-10,
        5.192679165254041e-15,
        9.358944242306784e-11,
    ],
    [
        0.0005313079364639922,
        -0.0005921664373536939,
        0.0002708782096718045,
        7.902353232660328e-07,
        -8.153969367561969e-05,
        5.61168275310625e-05,
        -1.8329116582843375e-05,
        -3.0796134506033047e-09,
        3.465155368803609e-06,
        -2.0291327396058603e-06,
        5.788792863149004e-07,
        2.338630673826657e-13,
        -8.828600746330484e-08,
        4.7435958880408125e-08,
        -1.2545415020710383e-08,
        8.649648858010293e-14,
        1.6846058979264062e-09,
        -8.575492823577594e-10,
        2.1598224929232125e-10,
    ],
    [
        0.00034436760689237765,
        5.171790908260592e-05,
        -0.00033493161081142234,
        0.0002812695154763237,
        -0.00010976582244684731,
        -1.2741009095484485e-07,
        2.7744451511563645e-05,
        -1.8263488805711332e-05,
        5.7876949497350525e-06,
        4.93875893393627e-10,
        -1.0595367014026043e-06,
        6.166714376110408e-07,
        -1.7562973359060463e-07,
        -1.297447328701544e-12,
        2.695423606288966e-08,
        -1.4578352908731272e-08,
        3.887645959386175e-09,
        -3.881002251019412e-17,
        -5.327994173877286e-10,
    ],
    [
        -0.0006526239185953094,
        0.0008394987206720873,
        -0.000438297098541721,
        -6.969091458420552e-07,
        0.00016644846642067547,
        -0.00012783517679769218,
        4.629953263691304e-05,
        4.557909867922708e-09,
        -1.0595271125805195e-05,
        6.783342904865167e-06,
        -2.1075476666258803e-06,
        -1.7213731432817144e-11,
        3.773587741611098e-07,
        -2.1867506700122867e-07,
        6.220228804018927e-08,
        6.597703826733e-16,
        -9.590386497425686e-09,
        5.213214492280807e-09,
        -1.3991589583935709e-09,
    ],
    [
        -0.0005967612901927463,
        -7.204895416020011e-05,
        0.0006782308837667328,
        -0.0006401475260262758,
        0.00027750107634328704,
        1.819700838046515e-07,
        -8.479507117068503e-05,
        6.105192082501531e-05,
        -2.1073920183404862e-05,
        -8.858589014125599e-10,
        4.5284535953805374e-06,
        -2.8427815022504407e-06,
        8.708234177864641e-07,
        3.6886101871706966e-12,
        -1.534469519070206e-07,
        8.862466778790695e-08,
        -2.5184812301826817e-08,
        -1.0225912098215092e-14,
        3.896947075815478e-09,
    ],
    [
        0.0013324454494800656,
        -0.0019144384985654776,
        0.0011089369134596636,
        9.9324041226423e-07,
        -0.0005087450129309319,
        0.00042735056665392886,
        -0.00016858853767910798,
        -8.1301893922785e-09,
        4.5284402370562144e-05,
        -3.127053674781734e-05,
        1.044986828530338e-05,
        4.8435226265680926e-11,
        -2.148256587345626e-06,
        1.329369701097492e-06,
        -4.029569309210103e-07,
        -1.756787766632329e-13,
        7.014504316366825e-08,
        -4.040787734999483e-08,
        1.1474026743371964e-08,
    ],
    [
        0.001579727660730835,
        0.00016251626278391583,
        -0.0020633421035543276,
        0.00213896861856891,
        -0.0010108559391263003,
        -3.99127055299192e-07,
        0.0003623502508476469,
        -0.00028143901463712157,
        0.00010449513336495887,
        2.12114184918303e-09,
        -2.5779417251947842e-05,
        1.7281818956040464e-05,
        -5.641377387290428e-06,
        -1.1024320105776174e-11,
        1.1223224418895174e-06,
        -6.869339637952674e-07,
        2.0653236975414888e-07,
        4.6714772409838506e-14,
        -3.5609886164949055e-08,
    ],
];

// Parts 121 and 128 of the project (patch sections 8 and 16); at the end of the file, so that the
// line numbers in `.cargo/mutants.toml` stay.

/// The logarithm of the gamma function: infinite at its poles, and NaN where the gamma
/// function is negative. Stirling's series from 10 on, the Taylor series at 2 with the
/// recurrence below, and the reflection formula for negative `x` (finding 030).
#[rustfmt::skip]
pub fn ln_gamma(x: f64) -> f64 {
    if x >= 10.0 {
        ln_gamma_from_ten(x)
    } else if x >= 0.5 {
        ln_gamma_below_ten(x)
    } else if x >= 0.0 {
        // ln Gamma(2 + x) - ln(x (1 + x))
        ln_gamma_near_two(x) - x.ln_1p() - x.ln()
    } else if x.floor() == x {
        f64::INFINITY
    } else if x > -150.0 {
        gamma(x).ln()
    } else {
        // The gamma function has the sign of the sine.
        consts::LN_PI - sin_pi(x).ln() - (-x).ln() - ln_gamma_from_ten(-x)
    }
}

/// `ln Gamma(z)` for `z >= 10`, Stirling's series (DLMF 5.11.1).
#[rustfmt::skip]
fn ln_gamma_from_ten(z: f64) -> f64 {
    (z - 0.5) * (z.ln() - 1.0) + (consts::LN_SQRT_2PI - 0.5 + ln_gamma_stirling_rest(z))
}

/// The gamma function: NaN at the negative integers, an infinity with the sign of `x` at 0.
/// Stirling's formula from 10 on, the Taylor series of `ln_gamma` at 2 with the recurrence
/// from -0.5 on, and the reflection formula below (finding 003).
#[rustfmt::skip]
pub fn gamma(x: f64) -> f64 {
    if x >= 10.0 {
        if x > 172.0 {
            return f64::INFINITY;
        }
        let (factor, root) = gamma_stirling_split(x);
        factor * root * root
    } else if x >= -0.5 {
        gamma_below_ten(x)
    } else if x.floor() == x {
        f64::NAN
    } else {
        // Gamma(x) Gamma(-x) = -pi / (x sin(pi x)), where -x is exact.
        let numerator = -f64_consts::PI / (x * sin_pi(x));
        if x > -10.0 {
            numerator / gamma_below_ten(-x)
        } else {
            // Below -200 it is less than 1e-350 next to a pole too.
            let (factor, root) = gamma_stirling_split((-x).min(200.0));
            numerator / factor / root / root
        }
    }
}

/// `sin(pi x)`, from the exact distance of `x` to the nearest integer.
#[rustfmt::skip]
fn sin_pi(x: f64) -> f64 {
    let nearest = x.round();
    let sine = (f64_consts::PI * (x - nearest)).sin();
    if nearest % 2.0 == 0.0 { sine } else { -sine }
}

/// `(c, r)` with `Gamma(z) = c r^2` for `z >= 10`: Stirling's formula (DLMF 5.11.3) with
/// exact exponents.
#[rustfmt::skip]
fn gamma_stirling_split(z: f64) -> (f64, f64) {
    (
        consts::SQRT_2PI * ln_gamma_stirling_rest(z).exp(),
        z.powf(0.5 * z - 0.25) * (-0.5 * z).exp(),
    )
}

/// `Gamma(z)` for `-1/2 <= z < 10`, from its values between 1.5 and 2.5.
#[rustfmt::skip]
fn gamma_below_ten(z: f64) -> f64 {
    if z < 0.5 {
        return ln_gamma_near_two(z).exp() / (z * (1.0 + z));
    }
    if z < 1.5 {
        return ln_gamma_near_two(z - 1.0).exp() / z;
    }
    let (t, p) = shift_to_two(z);
    ln_gamma_near_two(t).exp() * p
}

/// `(t, p)` with `Gamma(z) = p Gamma(2 + t)` and `|t| <= 1/2`, for `1.5 <= z < 10`.
#[rustfmt::skip]
fn shift_to_two(z: f64) -> (f64, f64) {
    let mut t = z;
    let mut p = 1.0;
    while t > 2.5 {
        t -= 1.0;
        p *= t;
    }
    (t - 2.0, p)
}
