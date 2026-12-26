//! `beta_reg` with the DiDonato-Morris prefactor, no cut-off next to
//! x = 1, a continued fraction that runs to convergence, the sums BUP and
//! BGRAT for one small and one large shape, Temme's uniform expansion
//! (BASYM) for both shapes large, and an entry that takes x and 1 - x
//! separately for the distributions that know 1 - x better than a rounded
//! difference (findings 019, 010, 021, 067 and 070); its inverse
//! `inv_beta_reg`, solved to full relative accuracy in both x and 1 - x
//! (finding 020); and the complete `beta` and `ln_beta` (115 and 139).

use crate::function::{erf, gamma};
use statrs::function::beta::BetaFuncError;

/// Computes the regularized lower incomplete beta function
/// `I_x(a,b) = 1/Beta(a,b) * int(t^(a-1)*(1-t)^(b-1), t=0..x)`
/// `a > 0`, `b > 0`, `1 >= x >= 0` where `a` is the first beta parameter,
/// `b` is the second beta parameter, and `x` is the upper limit of the
/// integral.
///
/// # Panics
///
/// if `a <= 0.0`, `b <= 0.0`, `x < 0.0`, or `x > 1.0`
#[rustfmt::skip]
pub fn beta_reg(a: f64, b: f64, x: f64) -> f64 {
    checked_beta_reg(a, b, x).unwrap()
}

/// Computes the regularized lower incomplete beta function
/// `I_x(a,b) = 1/Beta(a,b) * int(t^(a-1)*(1-t)^(b-1), t=0..x)`
/// `a > 0`, `b > 0`, `1 >= x >= 0` where `a` is the first beta parameter,
/// `b` is the second beta parameter, and `x` is the upper limit of the
/// integral.
///
/// # Errors
///
/// if `a <= 0.0`, `b <= 0.0`, `x < 0.0`, or `x > 1.0`
#[rustfmt::skip]
pub fn checked_beta_reg(a: f64, b: f64, x: f64) -> Result<f64, BetaFuncError> {
    checked_beta_reg_xy(a, b, x, 1.0 - x).map(|(i, _)| i)
}

/// `I_x(a, b)` and `1 - I_x(a, b)` (see [`beta_reg`]), given `x` and
/// `y = 1 - x` separately. A caller that knows `y` more accurately than a
/// rounded `1 - x` (for example `p` itself when `x = 1 - p`) passes it here,
/// so that the result keeps the digits that `1 - x` would lose. The caller
/// makes sure that `x + y = 1` up to rounding.
///
/// # Panics
///
/// if `a <= 0.0`, `b <= 0.0`, or `x` or `y` is outside `[0, 1]`
#[rustfmt::skip]
pub(crate) fn beta_reg_xy(a: f64, b: f64, x: f64, y: f64) -> (f64, f64) {
    checked_beta_reg_xy(a, b, x, y).unwrap()
}

/// [`beta_reg_xy`], with an error in place of the panic.
///
/// # Errors
///
/// if `a <= 0.0`, `b <= 0.0`, or `x` or `y` is outside `[0, 1]`
#[rustfmt::skip]
pub(crate) fn checked_beta_reg_xy(
    a: f64,
    b: f64,
    x: f64,
    y: f64,
) -> Result<(f64, f64), BetaFuncError> {
    if a <= 0.0 {
        return Err(BetaFuncError::ANotGreaterThanZero);
    }

    if b <= 0.0 {
        return Err(BetaFuncError::BNotGreaterThanZero);
    }

    if !(0.0..=1.0).contains(&x) || !(0.0..=1.0).contains(&y) {
        return Err(BetaFuncError::XOutOfRange);
    }

    // As before, a NaN or infinite shape gives NaN.
    if !a.is_finite() || !b.is_finite() {
        return Ok((f64::NAN, f64::NAN));
    }

    Ok(beta_reg_pair(a, b, x, y))
}

/// The most terms that `beta_cf`, `beta_series` and the sum in
/// `beta_reg_small_b` take. Each stops at the rounding level long before
/// (`beta_cf` needs of the order of `sqrt(min(a, b))` terms near the mean),
/// so this only bounds the work if they never get there.
#[rustfmt::skip]
const BETA_MAX_TERMS: u32 = 1_000_000;

/// `I_x(a, b)` and `1 - I_x(a, b)` for finite `a, b > 0`, `0 <= x <= 1`
/// and `y = 1 - x`. The larger one is formed as 1 minus the smaller, so
/// both have full relative accuracy. Of `x` and `y`, only the smaller is
/// used where a difference from 1 matters.
///
/// For both shapes above 3000 and `x` close to the mean `a / (a + b)`,
/// the uniform asymptotic expansion of `basym` is used: there the
/// continued fraction needs of the order of `sqrt(min(a, b))` terms, and
/// its terms `a + b + m` lose the step `m` to rounding when one shape is
/// many orders of magnitude larger than the other. For one shape at least
/// 15 and the other at most 3000, with `x` on the larger one's side of 1/2,
/// the sums of `beta_reg_small_b` are used: there the continued fraction
/// converges slowly near the mean and rounds badly when the small shape is
/// near 0. Elsewhere the continued fraction `beta_cf` gives the tail on the
/// side of the mean where `x` lies.
#[rustfmt::skip]
fn beta_reg_pair(a: f64, b: f64, x: f64, y: f64) -> (f64, f64) {
    if x == 0.0 {
        return (0.0, 1.0);
    }
    if y == 0.0 {
        return (1.0, 0.0);
    }
    let (d, e) = beta_power_exponent(a, b, x, y);
    let bt = beta_power_scale(a, b) * (-e).exp();
    if a > BASYM_MIN_SHAPE
        && b > BASYM_MIN_SHAPE
        && let Some(pair) = basym(a, b, d, e, bt)
    {
        return pair;
    }
    let small = if b <= 3000.0 && a >= 15.0 && x >= 0.5 {
        beta_reg_small_b(a, b, x, y, (-y).ln_1p(), bt)
    } else if a <= 3000.0 && b >= 15.0 && x <= 0.5 {
        beta_reg_small_b(b, a, y, x, (-x).ln_1p(), bt).map(|(j, i)| (i, j))
    } else {
        None
    };
    if let Some(pair) = small {
        return pair;
    }
    // The side of the mean comes from the sign of `d`, which is formed from
    // the smaller of `x` and `y`: next to 1, `x` and `a / (a + b)` can
    // both round to 1.
    if d < 0.0 {
        let i = bt / (a * beta_cf(a, b, x));
        (i, 1.0 - i)
    } else {
        let j = bt / (b * beta_cf(b, a, y));
        (1.0 - j, j)
    }
}

/// The continued fraction of DLMF 8.17.22,
/// `I_x(a, b) = x^a (1 - x)^b / (a B(a, b)) / f` with
/// `f = 1 + d_1 / (1 + d_2 / (1 + ...))`,
/// `d_(2m) = m (b - m) x / ((a + 2m - 1) (a + 2m))` and
/// `d_(2m+1) = -(a + m) (a + b + m) x / ((a + 2m) (a + 2m + 1))`,
/// evaluated forwards by the modified Lentz method (DLMF 3.10; Thompson and
/// Barnett, J. Comput. Phys. 64 (1986) 490-509) until a step changes `f` by
/// less than an ulp. It converges fast for `x` below the mean `a / (a + b)`.
#[rustfmt::skip]
fn beta_cf(a: f64, b: f64, x: f64) -> f64 {
    let tiny = f64::MIN_POSITIVE / f64::EPSILON;
    let mut f = 1.0;
    let mut c = 1.0;
    let mut d = 0.0;
    for n in 1..=BETA_MAX_TERMS {
        let m = f64::from(n / 2);
        let dn = if n % 2 == 0 {
            m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m))
        } else {
            let dn = -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0));
            if dn.is_finite() {
                dn
            } else {
                // The products overflow (a shape above about 1e154, or
                // `a (a + b)` above the largest double): two ratios instead.
                -((a + m) / (a + 2.0 * m)) * ((a + b + m) / (a + 2.0 * m + 1.0)) * x
            }
        };
        d = 1.0 + dn * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = 1.0 + dn / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() <= f64::EPSILON {
            break;
        }
    }
    f
}

/// `I_x(a, b)` and `1 - I_x(a, b)` for `a >= 15`, `b <= 3000` and
/// `1/2 <= x < 1`, given `x`, `y = 1 - x`, `ln x` and
/// `bt = x^a y^b / B(a, b)`.
///
/// Where `y (a + b) <= b`, `1 - I_x(a, b) = I_y(b, a)` is the series of
/// `beta_series`. Otherwise, with `b0 = b - n` in `(0, 1]`, the recurrence
/// DLMF 8.17.20 gives
///
/// `I_x(a, b) = I_x(a, b0) + sum_(k=0)^(n-1) T_k`,
/// `T_k = x^a y^(b0+k) / ((b0 + k) B(a, b0 + k))`,
/// `T_(k+1) = T_k y (a + b0 + k) / (b0 + k + 1)`,
///
/// (DiDonato and Morris, ACM TOMS 18 (1992) 360-373, BUP), with
/// `I_x(a, b0)` from `bgrat`. Here each ratio is at least about 1, so the
/// sum starts from its largest term, `T_(n-1)`, formed by
/// `beta_power_terms`, and works down; terms too small for a double then
/// underflow harmlessly, and where `I_x(a, b0)` underflows too, the sum
/// alone is `I`. `None` where both underflow.
#[rustfmt::skip]
fn beta_reg_small_b(a: f64, b: f64, x: f64, y: f64, ln_x: f64, bt: f64) -> Option<(f64, f64)> {
    if y * (a + b) <= b {
        let j = beta_series(b, a, y, bt);
        return Some((1.0 - j, j));
    }
    let n = if b <= 1.0 { 0.0 } else { b.ceil() - 1.0 };
    let b0 = b - n;
    let mut sum = 0.0;
    if n > 0.0 {
        let mut k = n - 1.0;
        let mut term = beta_power_terms(b0 + k, a, y, x) / (b0 + k);
        loop {
            sum += term;
            if k == 0.0 {
                break;
            }
            k -= 1.0;
            term *= (b0 + k + 1.0) / (y * (a + b0 + k));
        }
    }
    let i = match bgrat(a, b0, ln_x) {
        Some(i0) => i0 + sum,
        None if sum >= 1e-290 => sum,
        None => return None,
    };
    Some((i, 1.0 - i))
}

/// `I_x(a, b)` for `a >= 15` and `0 < b <= 1`, given `ln x` for
/// `1/2 <= x < 1`, by the asymptotic expansion for large `a` of DiDonato
/// and Morris, ACM TOMS 18 (1992) 360-373, section 9 (their BGRAT, after
/// Temme's expansion in the incomplete gamma function). With
/// `T = a + (b - 1) / 2` and `u = -T ln x`,
///
/// `I_x(a, b) = Gamma(a + b) / (Gamma(a) T^b) (Q(b, u) + H sum_n p_n J_n)`,
///
/// where `H = u^b e^-u / Gamma(b)`, `p_0 = 1`,
/// `p_n = (b - 1) / (2n + 1)! + (1 / n) sum_(m=1)^(n-1) (m b - n) p_(n-m) / (2m + 1)!`,
/// `J_0 = Q(b, u) / H` and
/// `J_n = ((b + 2n - 2) (b + 2n - 1) J_(n-1) + (u + b + 2n - 1) (ln(x) / 2)^(2n - 2)) / (4 T^2)`.
/// Each term is at most the previous one's size times `(ln x)^2 / (4 T^2)`
/// or `1 / T^2`, so for `x >= 1/2` and `a >= 15` fewer than 30 terms reach
/// the rounding level. `Gamma(a + b) / (Gamma(a) T^b)` is
/// `R(a) / R(a + b) exp(b ln(1 + (b + 1) / (2 T)) - a g(b / a))` with `R`
/// from `gamma::rgamma_scaled` and `g(t) = t - ln(1 + t)`, every term
/// small. `None` where `H` underflows.
#[rustfmt::skip]
fn bgrat(a: f64, b: f64, ln_x: f64) -> Option<f64> {
    let t = a + (b - 1.0) / 2.0;
    let u = -t * ln_x;
    let h = gamma::gamma_power_terms(b, u);
    if h < f64::MIN_POSITIVE {
        return None;
    }
    let q = gamma::gamma_ur(b, u);
    let (c, _) = sum_and_error(a, b);
    let ratio = gamma::rgamma_scaled(a) / gamma::rgamma_scaled(c)
        * (b * ((b + 1.0) / (2.0 * t)).ln_1p() - gamma::rlog1_near_zero(a, b)).exp();
    let l2 = (ln_x / 2.0) * (ln_x / 2.0);
    let t4 = 4.0 * t * t;
    // p[n] and (2n + 1)!
    let mut p = [0.0; 30];
    let mut odd_fact = [0.0; 30];
    p[0] = 1.0;
    odd_fact[0] = 1.0;
    let mut j = q / h;
    let mut l2_pow = 1.0;
    let mut sum = 0.0;
    for n in 1..30 {
        let nf = n as f64;
        odd_fact[n] = odd_fact[n - 1] * (2.0 * nf) * (2.0 * nf + 1.0);
        let mut s = 0.0;
        for m in 1..n {
            s += (m as f64 * b - nf) * p[n - m] / odd_fact[m];
        }
        p[n] = s / nf + (b - 1.0) / odd_fact[n];
        let b2 = b + 2.0 * nf - 2.0;
        j = (b2 * (b2 + 1.0) * j + (u + b2 + 1.0) * l2_pow) / t4;
        l2_pow *= l2;
        let term = p[n] * j;
        sum += term;
        if term.abs() <= f64::EPSILON * (q / h + sum).abs() {
            break;
        }
    }
    Some(ratio * (q + h * sum))
}

/// `I_x(a, b) = bt / a sum_n (a + b)_n / (a + 1)_n x^n` (DLMF 8.17.8 with
/// the Pochhammer symbols of DLMF 5.2.4), given
/// `bt = x^a (1 - x)^b / B(a, b)`. All terms are positive, so nothing
/// cancels; it is used where `(a + b) x <= a`, so the terms shrink from the
/// start.
#[rustfmt::skip]
fn beta_series(a: f64, b: f64, x: f64, bt: f64) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for n in 0..BETA_MAX_TERMS {
        let n = f64::from(n);
        term *= (a + b + n) / (a + 1.0 + n) * x;
        sum += term;
        if term < sum * f64::EPSILON {
            break;
        }
    }
    bt / a * sum
}

/// `x^a y^b / B(a, b)` for finite `a, b > 0`, `0 < x < 1` and `y = 1 - x`.
///
/// Forming the logarithms of the factors separately, as in
/// `ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a ln x + b ln(1 - x)`,
/// rounds terms far larger than their sum (1e6 at `a = 1e5`), and the
/// exponential turns that absolute error into a relative one. With
/// `c = a + b` and `d = c x - a`, the value equals
///
/// `R(a) R(b) / R(c) exp(-(a g(d / a) + b g(-d / b)))`,
///
/// where `R(z) = z^z e^-z / Gamma(z)` (`gamma::rgamma_scaled`) and
/// `g(t) = t - ln(1 + t) >= 0`, because `a (d / a) + b (-d / b) = 0`. Every
/// term is now of the size of the result's logarithm. This is the form of
/// DiDonato and Morris, ACM TOMS 18 (1992) 360-373 (BRCOMP, with their
/// RLOG1 = g), with Stirling's series for `R` as in Temme, Special
/// Functions (1996), section 11.3. `d` is formed with a fused multiply-add
/// and the rounding error of `a + b`, so it is accurate next to the mean
/// `x = a / (a + b)`, where its terms cancel, and `ln(1 - x)` (from `y`)
/// is used only where `g` is large (`gamma::rlog1_scaled`).
#[rustfmt::skip]
fn beta_power_terms(a: f64, b: f64, x: f64, y: f64) -> f64 {
    beta_power_scale(a, b) * (-beta_power_exponent(a, b, x, y).1).exp()
}

/// `R(a) R(b) / R(a + b)` of `beta_power_terms`.
#[rustfmt::skip]
pub(crate) fn beta_power_scale(a: f64, b: f64) -> f64 {
    let (c, _) = sum_and_error(a, b);
    // R(b) / R(c) first: for tiny a and b, R(a) R(b) alone could underflow.
    gamma::rgamma_scaled(a) * (gamma::rgamma_scaled(b) / gamma::rgamma_scaled(c))
}

/// `d = (a + b) x - a` and `e = a g(d / a) + b g(-d / b) >= 0` of
/// `beta_power_terms`. `d` is formed from the smaller of `x` and `y`
/// (as `b - (a + b) y` from `y`), so it keeps its relative accuracy when
/// the caller knows `y` better than `1 - x`.
#[rustfmt::skip]
fn beta_power_exponent(a: f64, b: f64, x: f64, y: f64) -> (f64, f64) {
    let (c, c_err) = sum_and_error(a, b);
    let d = if x <= y {
        x.mul_add(c, -a) + x * c_err
    } else {
        -(y.mul_add(c, -b) + y * c_err)
    };
    // ln(1 + d / a) = ln(x c / a) and ln(1 - d / b) = ln(y c / b), used
    // only where those are far from 0. The products overflow only for
    // subnormal a or b, where n g(t) is then d.
    let e = gamma::rlog1_scaled(a, d, (x * c / a).min(f64::MAX).ln())
        + gamma::rlog1_scaled(b, -d, (y * c / b).min(f64::MAX).ln());
    (d, e)
}

/// `basym` is used where both shapes are above this (where `beta_cf`
/// starts to need thousands of terms near the mean). The expansion's
/// terms shrink like powers of `1 / min(a, b)`, so 30 terms are far more
/// than enough there.
#[rustfmt::skip]
const BASYM_MIN_SHAPE: f64 = 3000.0;

/// `basym` is used for `|u| <= BASYM_MAX_U` (see there). The power series
/// in `u` converges for `|u| < sqrt(2 pi)`, so 30 terms reach the
/// rounding level for `|u| <= 1/2`. Further out, which for shapes above
/// 3000 is more than 25 standard deviations from the mean, `beta_cf`
/// converges fast.
#[rustfmt::skip]
const BASYM_MAX_U: f64 = 0.5;

/// The number of terms of `basym`'s series.
#[rustfmt::skip]
const BASYM_TERMS: usize = 30;

/// `I_x(a, b)` and `1 - I_x(a, b)` for both shapes large and `x` close to
/// the mean, given `d = (a + b) x - a`, `e = a g(d / a) + b g(-d / b)`
/// (`beta_power_exponent`) and `bt = x^a (1 - x)^b / B(a, b)`; `None`
/// where `x` is too far from the mean.
///
/// This is the uniform asymptotic expansion of Temme (Special Functions,
/// 1996, section 11.3.3; SIAM J. Math. Anal. 18 (1987) 1638-1663; DLMF
/// 8.18(ii)), the method that DiDonato and Morris, ACM TOMS 18 (1992)
/// 360-373, use for both shapes large (their BASYM), in the following
/// form. Let `p <= q` be the shapes, `N = p + q`, `r = p / q`, and write
/// `I_x(p, q)` as an integral over `t`. With `t = (p / N) (1 + w)` and
/// `u` defined by
///
/// `psi_2 u^2 = psi(w) = -ln(1 + w) - ln(1 - r w) / r`,
/// `psi_2 = (1 + r) / 2`, `u` of the sign of `w`,
///
/// the exponent `p ln t + q ln(1 - t)` becomes `-A u^2` up to a constant,
/// with `A = p psi_2`, and
///
/// `I_x(p, q) = K sqrt(A / pi) int_(-inf)^(u_x) exp(-A u^2) g(u) du`,
///
/// where `g(u) = u / w(u)` (so `g(0) = 1`), `K = Gamma*(N) / (Gamma*(p)
/// Gamma*(q))` with `Gamma*` the gamma function divided by its Stirling
/// approximation, and `A u_x^2 = e`. Integrating the power series
/// `g(u) = sum_k c_k u^k` term by term, with `M_k = int_(-inf)^(u_x)
/// exp(-A u^2) u^k du = (k - 1) / (2 A) M_(k-2) - u_x^(k-1) e^-e / (2 A)`,
/// and using that the integral over the whole line is 1 (which fixes the
/// sum of the `M_0` parts to `1 / K`), gives
///
/// `I_x(p, q) = erfc(-u_x sqrt(A)) / 2 + bt / p sum_(k>=1) c_k B_k`,
/// `B_k = (k - 1) / (2 A) B_(k-2) - u_x^(k-1)`, `B_(-1) = B_0 = 0`,
///
/// where `K e^-e / (2 sqrt(pi A)) = bt / p`. The series is asymptotic in
/// `1 / A`, with an error of the order of `exp(-2 pi A)` from where the
/// power series of `g` stops converging; for `|u_x| <= 1/2` and `p > 3000`
/// it is far below the rounding level after 30 terms. The tail on the
/// side of the mean where `x` lies is computed this way and the other as
/// 1 minus it; `I_x(a, b) = 1 - I_(1-x)(b, a)` gives the case `a > b`.
#[rustfmt::skip]
fn basym(a: f64, b: f64, d: f64, e: f64, bt: f64) -> Option<(f64, f64)> {
    // The smaller shape first; d_s = (p + q) x_s - p for its own x_s.
    let (p, q, d_s) = if a <= b { (a, b, d) } else { (b, a, -d) };
    let r = p / q;
    let big_a = p * (1.0 + r) / 2.0;
    let u = (e / big_a).sqrt().copysign(d_s);
    // NaN counts as outside.
    let inside = u.abs() <= BASYM_MAX_U;
    if !inside {
        return None;
    }
    let c = basym_coefficients(r);
    // B_k from B_(k-2) and B_(k-1), starting from B_(-1) = B_0 = 0.
    let mut b_2 = 0.0;
    let mut b_1 = 0.0;
    let mut u_pow = 1.0;
    let mut sum = 0.0;
    for (k, ck) in c.iter().enumerate().skip(1) {
        let bk = (k as f64 - 1.0) / (2.0 * big_a) * b_2 - u_pow;
        sum += ck * bk;
        u_pow *= u;
        b_2 = b_1;
        b_1 = bk;
    }
    let correction = bt / p * sum;
    let half_erfc = 0.5 * erf::erfc(e.sqrt());
    let (lower, upper) = if d_s <= 0.0 {
        let lower = half_erfc + correction;
        (lower, 1.0 - lower)
    } else {
        let upper = half_erfc - correction;
        (1.0 - upper, upper)
    };
    Some(if a <= b {
        (lower, upper)
    } else {
        (upper, lower)
    })
}

/// The coefficients `c_0 .. c_29` of `g(u) = u / w(u) = sum_k c_k u^k` in
/// `basym`, for the ratio `r = p / q` of the shapes (`0 < r <= 1`).
///
/// With `psi(w) = sum_(n>=2) psi_n w^n`, `psi_n = ((-1)^n + r^(n-1)) / n`
/// (the Taylor series of the logarithms), `u = w h(w)` with
/// `h(w) = sqrt(psi(w) / (psi_2 w^2)) = exp(l(w))`,
/// `l = ln(1 + sum_(m>=1) (psi_(m+2) / psi_2) w^m) / 2`, and `g = h(w(u))`.
/// The Lagrange-Buermann inversion formula (DLMF 1.10.13 in the form
/// `[u^n] H(w(u)) = [w^(n-1)] H'(w) h(w)^-n / n` for `u = w h(w)`) gives
/// `c_0 = 1`, `c_1 = l_1` and `c_n = -[w^n] exp((1 - n) l(w)) / (n - 1)`
/// for `n >= 2`. The logarithm and exponential of the power series use
/// the recurrences of their derivatives (Knuth, TAOCP vol. 2, 4.7). Every
/// coefficient here is at most about 1 in size, so nothing cancels.
#[rustfmt::skip]
fn basym_coefficients(r: f64) -> [f64; BASYM_TERMS] {
    const N: usize = BASYM_TERMS;
    let psi_2 = (1.0 + r) / 2.0;
    // s[m] = psi_(m+2) / psi_2 for m = 1 .. N - 1.
    let mut s = [0.0; N];
    let mut r_pow = r; // r^(n-1) for n = 2
    let mut sign = 1.0; // (-1)^n for n = 2
    for (m, sm) in s.iter_mut().enumerate().skip(1) {
        r_pow *= r;
        sign = -sign;
        let n = (m + 2) as f64;
        *sm = (sign + r_pow) / n / psi_2;
    }
    // l = ln(1 + S) / 2, from n L_n = n S_n - sum_(k=1)^(n-1) k L_k S_(n-k).
    let mut l = [0.0; N];
    for n in 1..N {
        let mut acc = n as f64 * s[n];
        for k in 1..n {
            acc -= k as f64 * l[k] * s[n - k];
        }
        l[n] = acc / n as f64;
    }
    for ln in l.iter_mut() {
        *ln *= 0.5;
    }
    let mut c = [0.0; N];
    c[0] = 1.0;
    c[1] = l[1];
    // F = exp(G), G = (1 - n) l: F_0 = 1, F_m = sum_(k=1)^m k G_k F_(m-k) / m.
    let mut f = [0.0; N];
    for n in 2..N {
        let scale = 1.0 - n as f64;
        f[0] = 1.0;
        for m in 1..=n {
            let mut acc = 0.0;
            for k in 1..=m {
                acc += k as f64 * scale * l[k] * f[m - k];
            }
            f[m] = acc / m as f64;
        }
        c[n] = -f[n] / (n as f64 - 1.0);
    }
    c
}

/// `I_x(a, b)` for finite `a, b > 0` and `x = (num / den)^2` so small that
/// `(a + b) x <= 1e-17`, given `num >= 0` and `den > 0`; `None` otherwise.
/// For callers whose `x` is a ratio that can underflow (or whose square
/// can), such as Student's t distribution far in its tails.
///
/// Then `(1 - x)^b` and the series of DLMF 8.17.8 are 1 to within
/// `2 (a + b) x`, so `I_x(a, b) = x^a / (a B(a, b))
/// = R(a) R(b) / R(a + b) / a (x (a + b) / a)^a (b / (a + b))^-b`, with `R`
/// as in `beta_power_terms` (the value of `x^a (1 - x)^b / B(a, b)` at the
/// mean `x = a / (a + b)`). The power is formed from `num` and `den`
/// directly, in logarithms only where its base would underflow.
#[rustfmt::skip]
pub(crate) fn beta_reg_small_x(a: f64, b: f64, num: f64, den: f64) -> Option<f64> {
    let (c, _) = sum_and_error(a, b);
    let s = num / den;
    // NaN counts as not small.
    let small = c * s * s <= 1e-17;
    if !small {
        return None;
    }
    let root_num = num * (c / a).sqrt();
    let base = root_num / den;
    let power = if base >= f64::MIN_POSITIVE {
        base.powf(2.0 * a)
    } else {
        (2.0 * a * (root_num.ln() - den.ln())).exp()
    };
    if power == 0.0 {
        return Some(0.0);
    }
    Some(beta_power_scale(a, b) / a * power * (-b * (-a / c).ln_1p()).exp())
}

/// [`beta_reg_xy`] for a whole-number second shape `b`, which can have
/// more digits than an `f64` holds (above 2^53), such as the `k + 1` of
/// the negative binomial distribution's cdf at a count `k`.
///
/// The pair is computed at the nearest `f64` to `b`, `b0`, and moved to
/// `b` with the recurrence `I_x(a, c + 1) = I_x(a, c) + T(c)`,
/// `T(c) = x^a (1 - x)^c / (c B(a, c))` (DLMF 8.17.21), whose terms follow
/// from `T(b0) = beta_power_terms(a, b0, x, y) / b0` by
/// `T(c + 1) = T(c) (1 - x) (1 + (a - 1) / (c + 1))`. Far in a tail, a
/// change of 1 in `b` moves the answer by more than the rounding level
/// (at `a = 1e6`, `x = 1e-10`, `b = 9.9e15` by 1e-12 relative), so the
/// rounded `b0` alone is not enough there. `|b - b0|` is at most 2^11 for
/// `b <= 2^64`. The caller gives `x > 0`.
///
/// # Panics
///
/// as [`beta_reg_xy`]
#[rustfmt::skip]
pub(crate) fn beta_reg_xy_whole_b(a: f64, b: u128, x: f64, y: f64) -> (f64, f64) {
    let b0 = b as f64;
    let (i, j) = beta_reg_xy(a, b0, x, y);
    // b0 is a whole number of at most 2^128, so it converts back exactly.
    let delta = b as i128 - b0 as u128 as i128;
    // At y = 0 the pair is (1, 0) for every b (the terms would be 0 times
    // an infinite power). A NaN pair stays NaN.
    if delta == 0 || y == 0.0 {
        return (i, j);
    }
    let mut t = beta_power_terms(a, b0, x, y) / b0;
    let mut sum = 0.0;
    if delta > 0 {
        for m in 0..delta {
            sum += t;
            t *= y * (1.0 + (a - 1.0) / (b0 + (m + 1) as f64));
        }
    } else {
        for m in 0..-delta {
            t /= y * (1.0 + (a - 1.0) / (b0 - m as f64));
            sum -= t;
        }
    }
    (i + sum, j - sum)
}

/// `a + b` and its rounding error (Knuth's two-sum, TAOCP vol. 2, 4.2.2).
#[rustfmt::skip]
fn sum_and_error(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bv = s - a;
    (s, (a - (s - bv)) + (b - bv))
}

/// Computes the inverse of the regularized incomplete beta function: the
/// `x` with `I_x(a, b) = p` (see [`beta_reg`]), for `a > 0`, `b > 0` and
/// `0 <= p <= 1`.
///
/// The root has full relative accuracy for every `p`, down to the smallest
/// subnormal double: it is `0` where the root is below the smallest positive
/// double, and `1` where `1 - x` is below half an ulp of 1. NaN for an
/// infinite shape, and (where debug assertions are off) for a NaN `p` or
/// shape.
///
/// Verified accuracy (fix 0006, part 78): within 2e-13 of mpmath, or one ulp
/// of `p`'s effect, for shapes 1e-3 to 1e8 at every `p` (the grids and 3,736
/// random points); for `p >= 1e-10` the root brackets `p` in `beta_reg` for
/// shapes 1e-75 to 1e285. With a shape above about 1e9 and `p` below about
/// 1e-200 it can be wrong (1e-12 at 1e10, far more above 1e19).
#[rustfmt::skip]
pub fn inv_beta_reg(a: f64, b: f64, x: f64) -> f64 {
    debug_assert!((0.0..=1.0).contains(&x) && a > 0.0 && b > 0.0);
    inv_beta_reg_odds(a, b, x).0
}

/// The root `x` of [`inv_beta_reg`] with `1 - x` and `ln(x / (1 - x))`,
/// for `a > 0`, `b > 0` and `0 <= p <= 1`. `x` and `1 - x` both have full
/// relative accuracy and the logarithm an error of a few ulps of its size,
/// so a caller that turns the root into another variable, such as
/// Student's t or the F ratio, keeps its digits where `x` is close to 1
/// (from `1 - x`) and where `x` underflows (from the logarithm).
///
/// Below the median (`p < 1/2`) the root of `I_x(a, b) = p` is sought, at or
/// above it that of `I_y(b, a) = 1 - p` (exact for `p >= 1/2`) in
/// `y = 1 - x`, so the smaller tail is always matched to full relative
/// accuracy. A root whose `x` or `1 - x` lies in the small-x region of
/// `inv_beta_reg_lower` comes from the closed form there whichever tail is
/// smaller, so that the small one of `x` and `1 - x` and the logarithm keep
/// their digits where it underflows.
#[rustfmt::skip]
pub(crate) fn inv_beta_reg_odds(a: f64, b: f64, p: f64) -> (f64, f64, f64) {
    if p.is_nan() || !a.is_finite() || !b.is_finite() {
        (f64::NAN, f64::NAN, f64::NAN)
    } else if p <= 0.0 {
        (0.0, 1.0, f64::NEG_INFINITY)
    } else if p >= 1.0 {
        (1.0, 0.0, f64::INFINITY)
    } else if !(a + b).is_finite() {
        // Both shapes are above 1e292, so the distribution is a step at its
        // mean to within 1e-146 relative.
        (1.0 / (1.0 + b / a), 1.0 / (1.0 + a / b), a.ln() - b.ln())
    } else if p < 0.5 {
        // A root so close to 1 that `1 - x` is in the small-x region of
        // `I_y(b, a) = 1 - p` comes from there, so that `1 - x` and the
        // logarithm keep their digits where `1 - x` underflows.
        let (_, _, ln_bound, ln_small) = inv_beta_reg_terms(b, a, 1.0 - p);
        if ln_bound <= ln_small {
            let (y, x, s) = inv_beta_reg_small(ln_bound);
            (x, y, -s)
        } else {
            inv_beta_reg_lower(a, b, p)
        }
    } else {
        // Likewise a root in the small-x region of `I_x(a, b) = p` comes
        // from there although `p` is the larger tail.
        let (_, _, ln_bound, ln_small) = inv_beta_reg_terms(a, b, p);
        if ln_bound <= ln_small {
            inv_beta_reg_small(ln_bound)
        } else {
            let (y, x, s) = inv_beta_reg_lower(b, a, 1.0 - p);
            (x, y, -s)
        }
    }
}

/// One shape at least this large (with the other at most 1e100) makes
/// `inv_beta_reg_lower` use the gamma limit.
const BETA_INV_HUGE: f64 = 1e290;

/// Tail probabilities below this are handled through their logarithms in
/// `inv_beta_reg_lower`, away from the subnormal range.
#[rustfmt::skip]
const BETA_INV_TINY: f64 = 1e-290;

/// Where `(a + b) x` is at most this, `I_x(a, b) = x^a / (a B(a, b))` to
/// within this relative error (the region of `beta_reg_small_x`).
#[rustfmt::skip]
const BETA_INV_SMALL_X: f64 = 1e-17;

/// For `inv_beta_reg_lower` and `inv_beta_reg_odds`: `ln B'` with
/// `B' = beta_power_scale(a, b)`, `ln(a B(a, b))`, the logarithm of the
/// small-x root `(p a B(a, b))^(1 / a)` and that of the edge of the small-x
/// region, `1e-17 / (a + b)`, for finite `a, b > 0` and `0 < p <= 1`.
#[rustfmt::skip]
fn inv_beta_reg_terms(a: f64, b: f64, p: f64) -> (f64, f64, f64, f64) {
    let (c, _) = sum_and_error(a, b);
    let ln_scale = beta_power_scale(a, b).ln();
    let ln_a_beta = if a <= 0.5 {
        ln_a_beta_small_a(a, b)
    } else {
        // ln(1 + a / b) is ln a - ln b to within an ulp where a / b
        // overflows.
        let r = a / b;
        let ln_r = if r.is_finite() { r.ln_1p() } else { a.ln() - b.ln() };
        a.ln() - ln_scale - a * (b / a).ln_1p() - b * ln_r
    };
    let ln_bound = (p.ln() + ln_a_beta) / a;
    (ln_scale, ln_a_beta, ln_bound, BETA_INV_SMALL_X.ln() - c.ln())
}

/// `ln(a B(a, b))` for `0 < a <= 1/2` and finite `b > 0`, as
/// `ln Gamma(1 + a) + (ln Gamma(b) - ln Gamma(b + a))`, with an absolute
/// error of a few ulps of `a` (of the size of the result) rather than of 1:
/// the small-x root divides it by `a`. `ln Gamma(1 + a)` comes from its
/// Taylor series (DLMF 5.7.3). The difference is shifted up to `z >= 10`
/// with `Gamma(z + 1) = z Gamma(z)` (DLMF 5.5.1), each step adding
/// `ln(1 + a / z)`, and there Stirling's formula (DLMF 5.11.1) gives
/// `ln Gamma(z) - ln Gamma(z + a) = a - a ln z - (z + a - 1/2) ln(1 + a / z)
/// + mu(z) - mu(z + a)`, whose terms are all of the size of `a`
/// (`mu` is the remainder of Stirling's series, at most 1/120 there).
#[rustfmt::skip]
fn ln_a_beta_small_a(a: f64, b: f64) -> f64 {
    let mut z = b;
    let mut diff = 0.0;
    while z < 10.0 {
        diff += (a / z).ln_1p();
        z += 1.0;
    }
    diff += a - a * z.ln() - (z + a - 0.5) * (a / z).ln_1p()
        + (gamma::ln_gamma_stirling_rest(z) - gamma::ln_gamma_stirling_rest(z + a));
    (gamma::ln_gamma_near_two(a) - a.ln_1p()) + diff
}

/// The root `x`, `1 - x` and `ln(x / (1 - x))` from `ln x` in the small-x
/// region of `inv_beta_reg_lower`.
#[rustfmt::skip]
fn inv_beta_reg_small(ln_x: f64) -> (f64, f64, f64) {
    let x = ln_x.exp();
    (x, 1.0 - x, ln_x - (-x).ln_1p())
}

/// The root `x` of `I_x(a, b) = p` for finite `a, b > 0` and `0 < p < 1/2`
/// (or `p = 1/2`), with `1 - x` and `ln(x / (1 - x))`.
///
/// Where the root is so small that `(a + b) x <= 1e-17`, the tail is
/// `x^a / (a B(a, b))` to within `1e-17` relative (so the root is within
/// `1e-17 / a`), and the root is
/// `ln x = (ln p + ln(a B(a, b))) / a`, with
/// `ln(a B(a, b)) = ln a - ln(R(a) R(b) / R(a + b)) - a ln(1 + b / a) - b ln(1 + a / b)`
/// from the form of `beta_power_terms` (every term of the size of the
/// result), so `ln x` stays finite where `x` underflows. For `b >= 1` that
/// root is a lower bound on the true one everywhere (`I_x(a, b) <=
/// x^a / (a B(a, b))`), for `b <= 1` an upper bound.
///
/// Elsewhere, Newton's method on the logarithm of the tail in
/// `s = ln(x / (1 - x))`: `G(s) = ln I_x(a, b) - ln p` is increasing, with
/// `dG/ds = x^a (1 - x)^b / B(a, b) / I_x(a, b)`, and concave (the density
/// of `s`, proportional to `e^(a s) / (1 + e^s)^(a + b)`, is log-concave, so
/// its cdf is too), so after at most one step past the root the iterates
/// approach it from below. `x` and `1 - x` are both carried and moved along
/// the logistic curve by each step, so neither is formed as 1 minus the
/// other. Steps are bounded (16 in `s`) and kept inside the bracket found
/// so far, with a bisection in `s` when a step would leave it; the iteration
/// stops when a step changes `s` by less than an ulp of 1, or when the
/// steps stop shrinking at the level of the rounding errors (below 1e-8).
/// Where `I_x(a, b)` is below 1e-290 its logarithm comes from the continued
/// fraction of `beta_cf` and the logarithm of its prefactor. This works
/// with the smaller tail as DiDonato and Morris, ACM TOMS 18 (1992)
/// 360-373, do, and is the method of the inverse in this crate's patched
/// sibling, the `puruspe` fix, written again here; no code is copied from
/// any library.
#[rustfmt::skip]
fn inv_beta_reg_lower(a: f64, b: f64, p: f64) -> (f64, f64, f64) {
    const MAX_ITERATIONS: usize = 200;
    const MAX_STEP: f64 = 16.0;
    // s for x < 1, from ln x.
    fn odds(ln_x: f64) -> f64 {
        ln_x - (-ln_x.exp()).ln_1p()
    }
    // Whether the root estimate (x, y) lies beyond (x0, y0) in s, comparing
    // the smaller of x and 1 - x.
    fn beyond((x, y): (f64, f64), (x0, y0): (f64, f64)) -> bool {
        if x <= 0.5 && x0 <= 0.5 {
            x > x0
        } else {
            y < y0
        }
    }
    fn with_odds((x, y): (f64, f64)) -> (f64, f64, f64) {
        (x, y, x.ln() - y.ln())
    }
    let ln_p = p.ln();
    let (ln_scale, ln_a_beta, ln_bound, ln_small) = inv_beta_reg_terms(a, b, p);
    if ln_bound <= ln_small {
        return inv_beta_reg_small(ln_bound);
    }
    // With one shape above 1e290 the root (or 1 - root) can lie below the
    // smallest normal double, where x (or 1 - x) has lost its digits;
    // there it comes from the gamma limit.
    if b >= BETA_INV_HUGE && a <= 1e100 {
        let ln_x = gamma::gamma_tail_inv(a, true, p).ln() - b.ln();
        return inv_beta_reg_small(ln_x);
    } else if a >= BETA_INV_HUGE && b <= 1e100 {
        let ln_y = gamma::gamma_tail_inv(b, false, p).ln() - a.ln();
        let (y, x, s) = inv_beta_reg_small(ln_y);
        return (x, y, -s);
    }
    // The root lies above x = 1e-17 / (a + b), and on one side of the bound.
    let bound = if ln_bound < 0.0 {
        odds(ln_bound)
    } else {
        f64::INFINITY
    };
    let start = inv_beta_reg_start(a, b, p, ln_p, ln_a_beta);
    let start = if b >= 1.0 {
        start.max(bound)
    } else {
        start.min(bound)
    };
    let s = if start.is_nan() {
        0.0
    } else {
        start.clamp(ln_small, 700.0)
    };
    let mut x = 1.0 / (1.0 + (-s).exp());
    let mut y = 1.0 / (1.0 + s.exp());
    let mut lo = (0.0, 1.0);
    let mut hi = (1.0, 0.0);
    let mut last = f64::INFINITY;
    for _ in 0..MAX_ITERATIONS {
        let (t, _) = beta_reg_pair(a, b, x, y);
        let (d, e) = beta_power_exponent(a, b, x, y);
        let ln_bt = ln_scale - e;
        // Below the mean (`d < 0`) the tail is `bt / (a beta_cf)`
        // (`beta_reg_pair`).
        let ln_t = if t < BETA_INV_TINY && d < 0.0 {
            ln_bt - (a * beta_cf(a, b, x)).ln()
        } else {
            t.ln()
        };
        let g = if t >= BETA_INV_TINY && p >= BETA_INV_TINY {
            (t / p).ln()
        } else {
            ln_t - ln_p
        };
        if g == 0.0 {
            return with_odds((x, y));
        } else if g > 0.0 {
            hi = (x, y);
        } else {
            lo = (x, y);
        }
        let dg = (ln_bt - ln_t).exp();
        let mut ds = -g / dg;
        // A NaN step (infinity over infinity) is bounded too.
        if ds.is_nan() || ds.abs() > MAX_STEP {
            ds = if g > 0.0 { -MAX_STEP } else { MAX_STEP };
        }
        let es = ds.exp();
        let den = y + x * es;
        let mut next = (x * es / den, y / den);
        // With `I_x(a, b)` below 1e-290 and `p` not, the root is bracketed
        // and `beta_cf` may not have converged (it needs of the order of
        // `a / |d|` terms), so the step is a bisection.
        let deep = t < BETA_INV_TINY && p >= BETA_INV_TINY && hi.1 > 0.0;
        if deep || !(beyond(next, lo) && beyond(hi, next)) {
            // With no bracket on one side the step can only have
            // underflowed to 0 or rounded to 1: the root rounds to that.
            if lo.0 == 0.0 || hi.1 == 0.0 {
                return with_odds(next);
            }
            let r = (lo.0 / lo.1).sqrt() * (hi.0 / hi.1).sqrt();
            next = (r / (1.0 + r), 1.0 / (1.0 + r));
            if !(beyond(next, lo) && beyond(hi, next)) {
                return with_odds((x, y));
            }
            ds = f64::INFINITY;
        }
        // Far out in a tail `G` is close to a parabola, where each step only
        // halves the distance; a stall counts as rounding noise only with
        // the tail within a factor e of `p`.
        if ds.abs() <= f64::EPSILON || (g.abs() < 1.0 && ds.abs() < 1e-8 && ds.abs() > 0.5 * last) {
            return with_odds(next);
        }
        last = ds.abs();
        (x, y) = next;
    }
    with_odds((x, y))
}

/// A starting value in `s = ln(x / (1 - x))` for `inv_beta_reg_lower`
/// (`0 < p <= 1/2`); it sets the number of steps, not the root found.
/// AS 64's start, with AS 109's (Carter's approximation) for `a, b > 1`,
/// written in `s` so it neither underflows nor rounds to 1.
// This code is based on the implementation in the ["special"][1] crate,
// which in turn is based on a [C implementation][2] by John Burkardt. The
// original algorithm was published in Applied Statistics and is known as
// [Algorithm AS 64][3] and [Algorithm AS 109][4].
//
// [1]: https://docs.rs/special/0.8.1/
// [2]: http://people.sc.fsu.edu/~jburkardt/c_src/asa109/asa109.html
// [3]: http://www.jstor.org/stable/2346798
// [4]: http://www.jstor.org/stable/2346887
//
// > Copyright 2014–2019 The special Developers
// >
// > Permission is hereby granted, free of charge, to any person obtaining a copy of
// > this software and associated documentation files (the "Software"), to deal in
// > the Software without restriction, including without limitation the rights to
// > use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of
// > the Software, and to permit persons to whom the Software is furnished to do so,
// > subject to the following conditions:
// >
// > The above copyright notice and this permission notice shall be included in all
// > copies or substantial portions of the Software.
// >
// > THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// > IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS
// > FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
// > COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER
// > IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
// > CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#[rustfmt::skip]
fn inv_beta_reg_start(a: f64, b: f64, p: f64, ln_p: f64, ln_a_beta: f64) -> f64 {
    // Algorithm AS 64
    // http://www.jstor.org/stable/2346798
    //
    // An approximation x₀ to x if found from (cf. Scheffé and Tukey, 1944)
    //
    // 1 + x₀   4p + 2q - 2
    // ------ = -----------
    // 1 - x₀      χ²(α)
    //
    // where χ²(α) is the upper α point of the χ² distribution with 2q
    // degrees of freedom and is obtained from Wilson and Hilferty's
    // approximation (cf. Wilson and Hilferty, 1931)
    //
    // χ²(α) = 2q (1 - 1 / (9q) + y(α) sqrt(1 / (9q)))^3,
    //
    // y(α) being Hastings' approximation (cf. Hastings, 1955) for the upper
    // α point of the standard normal distribution. If χ²(α) < 0, then
    //
    // x₀ = 1 - ((1 - α)q B(p, q))^(1 / q).
    //
    // Again if (4p + 2q - 2) / χ²(α) does not exceed 1, x₀ is obtained from
    //
    // x₀ = (αp B(p, q))^(1 / p).
    //
    // Hastings' approximation takes sqrt(-2 ln α) (sqrt(-ln(α^2)) underflows
    // for α below 1.5e-162).
    let r = (-2.0 * ln_p).sqrt();
    let q = r - (2.30753 + 0.27061 * r) / (1.0 + (0.99229 + 0.04481 * r) * r);
    if 1.0 < a && 1.0 < b {
        // Remark AS R19 and Algorithm AS 109
        // http://www.jstor.org/stable/2346887
        //
        // For a and b > 1, the approximation given by Carter (1947), which
        // improves the Fisher–Cochran formula, is generally better. For
        // other values of a and b en empirical investigation has shown that
        // the approximation given in AS 64 is adequate.
        let r = (q * q - 3.0) / 6.0;
        let s = 1.0 / (2.0 * a - 1.0);
        let t = 1.0 / (2.0 * b - 1.0);
        let h = 2.0 / (s + t);
        let w = q * (h + r).sqrt() / h - (t - s) * (r + 5.0 / 6.0 - 2.0 / (3.0 * h));
        // x₀ = a / (a + b exp(2w))
        (a / b).ln() - 2.0 * w
    } else {
        let ln_beta = ln_a_beta - a.ln();
        let mut t = 1.0 / (9.0 * b);
        t = 2.0 * b * (1.0 - t + q * t.sqrt()).powf(3.0);
        if t <= 0.0 {
            let ln_y = (((1.0 - p) * b).ln() + ln_beta) / b;
            (-ln_y.exp()).ln_1p() - ln_y
        } else {
            t = 2.0 * (2.0 * a + b - 1.0) / t;
            if t <= 1.0 {
                let ln_x = (ln_p + ln_a_beta) / a;
                ln_x - (-ln_x.exp()).ln_1p()
            } else {
                // x₀ = 1 - 2 / (t + 1)
                ((t - 1.0) / 2.0).ln()
            }
        }
    }
}

// Part 121 of the project (patch 0002); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// Computes the natural logarithm
/// of the beta function
/// where `a` is the first beta parameter
/// and `b` is the second beta parameter
/// and `a > 0`, `b > 0`.
///
/// # Panics
///
/// if `a <= 0.0` or `b <= 0.0`
#[rustfmt::skip]
pub fn ln_beta(a: f64, b: f64) -> f64 {
    checked_ln_beta(a, b).unwrap()
}

/// Computes the natural logarithm
/// of the beta function
/// where `a` is the first beta parameter
/// and `b` is the second beta parameter
/// and `a > 0`, `b > 0`.
///
/// Verified accuracy: against mpmath, a relative error of at most 1e-13
/// where `|ln B(a, b)| >= 0.002`, over the whole range of `f64`, and an
/// absolute error of at most 5e-15 where `ln B(a, b)` is closer to 0 (3e-16
/// of its value for `a` and `b` in `[3/4, 5/4]`).
///
/// # Errors
///
/// if `a <= 0.0` or `b <= 0.0`
#[rustfmt::skip]
pub fn checked_ln_beta(a: f64, b: f64) -> Result<f64, BetaFuncError> {
    if a <= 0.0 {
        Err(BetaFuncError::ANotGreaterThanZero)
    } else if b <= 0.0 {
        Err(BetaFuncError::BNotGreaterThanZero)
    } else {
        Ok(ln_beta_unchecked(a, b))
    }
}

/// Computes the beta function
/// where `a` is the first beta parameter
/// and `b` is the second beta parameter.
///
///
/// # Panics
///
/// if `a <= 0.0` or `b <= 0.0`
#[rustfmt::skip]
pub fn beta(a: f64, b: f64) -> f64 {
    checked_beta(a, b).unwrap()
}

/// Computes the beta function
/// where `a` is the first beta parameter
/// and `b` is the second beta parameter.
///
/// Verified accuracy: against mpmath, a relative error of at most 1e-14 over
/// the whole range of `f64` (below the smallest normal double, of that).
///
/// # Errors
///
/// if `a <= 0.0` or `b <= 0.0`
#[rustfmt::skip]
pub fn checked_beta(a: f64, b: f64) -> Result<f64, BetaFuncError> {
    if a <= 0.0 {
        Err(BetaFuncError::ANotGreaterThanZero)
    } else if b <= 0.0 {
        Err(BetaFuncError::BNotGreaterThanZero)
    } else {
        let (p, q) = beta_factors(a, b);
        Ok(p * q)
    }
}

/// `ln B(a, b)` for `a, b > 0`, never as a difference of large logarithms:
///
/// - for `a` and `b` in `[3/4, 5/4]`, where `ln B` has a zero at
///   `a = b = 1`, from `ln_beta_near_one`;
/// - for the smaller argument `a <= 1/2` as `ln(a B(a, b)) - ln a`, also
///   where `B` overflows;
/// - elsewhere the logarithm of `beta_factors`, and where that is not a
///   normal number, for `a <= b` and `r = a / b`,
///   `a ln(r / (1 + r)) - (b - 1/2) ln(1 + r) - ln R(a) + mu(b) - mu(a + b)`
///   (Stirling's formula DLMF 5.11.1 for `Gamma(b) / Gamma(a + b)`, with
///   `R` from `gamma::rgamma_scaled` and `mu` its remainder). There
///   `ln B < -700`, so `b > 500`, and the large terms have the same sign.
#[rustfmt::skip]
fn ln_beta_unchecked(a: f64, b: f64) -> f64 {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    if b == f64::INFINITY && !a.is_nan() {
        return f64::NEG_INFINITY;
    }
    let near_one = 0.75..=1.25;
    if near_one.contains(&a) && near_one.contains(&b) {
        return ln_beta_near_one(a - 1.0, b - 1.0);
    }
    if a <= 0.5 {
        return ln_a_beta_small_a(a, b) - a.ln();
    }
    let (p, q) = beta_factors(a, b);
    if (p * q).is_normal() {
        return (p * q).ln();
    }
    let r = a / b;
    let l = r.ln_1p();
    a * (r.ln() - l) - (b - 0.5) * l - gamma::rgamma_scaled(a).ln()
        + (gamma::ln_gamma_stirling_rest(b) - gamma::ln_gamma_stirling_rest(a + b))
}

/// `ln B(1 + s, 1 + t)` for `|s|, |t| <= 1/4`, where `1 + s` and `1 + t`
/// are `f64`s, to full relative accuracy next to the zero at `s = t = 0`.
/// With `ln Gamma(2 + z) = sum_k c_k z^k`
/// (DLMF 5.7.3) and `Gamma(z + 1) = z Gamma(z)` (DLMF 5.5.1) it is
///
/// `-ln((1 + s) (1 + t)) - sum_(k>=2) c_k q_k`, `q_k = (s + t)^k - s^k - t^k`,
///
/// where the terms in `c_1` have cancelled exactly. Each `q_k` is `s t`
/// times `p_k`, with `p_2 = 2` and
/// `p_(k+1) = (s + t) p_k + s^(k-1) + t^(k-1)`.
#[rustfmt::skip]
fn ln_beta_near_one(s: f64, t: f64) -> f64 {
    // Exact: a multiple of 2^-53 of size at most 1/2, as s and t are.
    let h = s + t;
    let (mut s_pow, mut t_pow) = (s, t);
    let mut p = 2.0;
    let mut sum = 0.0;
    for &c in &gamma::LN_GAMMA_NEAR_TWO[1..] {
        sum += c * p;
        p = h * p + (s_pow + t_pow);
        s_pow *= s;
        t_pow *= t;
    }
    -(h + s * t).ln_1p() - s * t * sum
}

/// `B(a, b)` for `a, b > 0` as a product of two factors, neither of which
/// underflows where `1 / B(a, b)` is finite. With `c = a + b`,
///
/// `B(a, b) = (a / c)^a (b / c)^b / (R(a) R(b) / R(c))`
///
/// (`beta_power_terms` at `x = a / c`), where no large terms cancel. The
/// power magnifies the rounding error of `w = a / c` by `a`, so it is put
/// back: `(a / c)^a = w^a exp(a - w c)` up to the square of that error,
/// with `a - w c` from a fused multiply-add and the rounding error of `c`.
#[rustfmt::skip]
pub(crate) fn beta_factors(a: f64, b: f64) -> (f64, f64) {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    let (c, c_err) = sum_and_error(a, b);
    if c == f64::INFINITY {
        // Both arguments are above 1e291 (or one is infinite).
        return (0.0, 0.0);
    }
    let power = |z: f64| {
        // z / c can underflow to 0, but (z / c)^z is then 1 to rounding.
        let w = (z / c).max(f64::from_bits(1));
        let rest = w.mul_add(-c, z) - w * c_err;
        // The limit only matters where w^z is 0 (0 times infinity is NaN).
        w.powf(z) * rest.min(700.0).exp()
    };
    (power(a) / beta_power_scale(a, b), power(b))
}
