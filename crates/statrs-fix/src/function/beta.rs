//! `beta_reg` with the DiDonato-Morris prefactor, no cut-off next to
//! x = 1, a continued fraction that runs to convergence, the sums BUP and
//! BGRAT for one small and one large shape, Temme's uniform expansion
//! (BASYM) for both shapes large, and an entry that takes x and 1 - x
//! separately for the distributions that know 1 - x better than a rounded
//! difference (findings 019, 010, 021, 067 and 070).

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
    if x < a / (a + b) {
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
            -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0))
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
fn beta_power_scale(a: f64, b: f64) -> f64 {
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
