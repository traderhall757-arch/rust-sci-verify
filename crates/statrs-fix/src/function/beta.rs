//! `beta_reg` with the DiDonato-Morris prefactor, no cut-off next to
//! x = 1, a continued fraction that runs to convergence, and the sums BUP
//! and BGRAT for one small and one large shape (findings 019, 010 and 021).

use crate::function::gamma;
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
    if a <= 0.0 {
        return Err(BetaFuncError::ANotGreaterThanZero);
    }

    if b <= 0.0 {
        return Err(BetaFuncError::BNotGreaterThanZero);
    }

    if !(0.0..=1.0).contains(&x) {
        return Err(BetaFuncError::XOutOfRange);
    }

    // As before, a NaN or infinite shape gives NaN.
    if !a.is_finite() || !b.is_finite() {
        return Ok(f64::NAN);
    }

    Ok(beta_reg_pair(a, b, x).0)
}

/// The most terms that `beta_cf`, `beta_series` and the sum in
/// `beta_reg_small_b` take. Each stops at the rounding level long before
/// (`beta_cf` needs of the order of `sqrt(min(a, b))` terms near the mean),
/// so this only bounds the work if they never get there.
#[rustfmt::skip]
const BETA_MAX_TERMS: u32 = 1_000_000;

/// `I_x(a, b)` and `1 - I_x(a, b)` for finite `a, b > 0` and `0 <= x <= 1`.
/// The larger one is formed as 1 minus the smaller, so both have full
/// relative accuracy.
///
/// For one shape at least 15 and the other at most 3000, with `x` on the
/// larger one's side of 1/2, the sums of `beta_reg_small_b` are used: there
/// the continued fraction converges slowly near the mean and rounds badly
/// when the small shape is near 0. Elsewhere the continued fraction
/// `beta_cf` gives the tail on the side of the mean `a / (a + b)` where
/// `x` lies.
#[rustfmt::skip]
fn beta_reg_pair(a: f64, b: f64, x: f64) -> (f64, f64) {
    if x == 0.0 || x == 1.0 {
        return (x, 1.0 - x);
    }
    let bt = beta_power_terms(a, b, x);
    let small = if b <= 3000.0 && a >= 15.0 && x >= 0.5 {
        beta_reg_small_b(a, b, 1.0 - x, x.ln(), bt)
    } else if a <= 3000.0 && b >= 15.0 && x <= 0.5 {
        beta_reg_small_b(b, a, x, (-x).ln_1p(), bt).map(|(j, i)| (i, j))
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
        let j = bt / (b * beta_cf(b, a, 1.0 - x));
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
/// `1/2 <= x < 1`, given `y = 1 - x`, `ln x` and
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
fn beta_reg_small_b(a: f64, b: f64, y: f64, ln_x: f64, bt: f64) -> Option<(f64, f64)> {
    if y * (a + b) <= b {
        let j = beta_series(b, a, y, bt);
        return Some((1.0 - j, j));
    }
    let n = if b <= 1.0 { 0.0 } else { b.ceil() - 1.0 };
    let b0 = b - n;
    let mut sum = 0.0;
    if n > 0.0 {
        let mut k = n - 1.0;
        let mut term = beta_power_terms(b0 + k, a, y) / (b0 + k);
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

/// `x^a (1 - x)^b / B(a, b)` for finite `a, b > 0` and `0 < x < 1`.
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
/// `x = a / (a + b)`, where its terms cancel, and `1 - x` is used only
/// where `g` is large (`gamma::rlog1_scaled`).
#[rustfmt::skip]
fn beta_power_terms(a: f64, b: f64, x: f64) -> f64 {
    let (c, c_err) = sum_and_error(a, b);
    let d = x.mul_add(c, -a) + x * c_err;
    // ln(1 + d / a) = ln(x c / a) and ln(1 - d / b) = ln((1 - x) c / b), used
    // only where those are far from 0. The products overflow only for
    // subnormal a or b, where n g(t) is then d.
    let e = gamma::rlog1_scaled(a, d, (x * c / a).min(f64::MAX).ln())
        + gamma::rlog1_scaled(b, -d, ((1.0 - x) * c / b).min(f64::MAX).ln());
    // R(b) / R(c) first: for tiny a and b, R(a) R(b) alone could underflow.
    gamma::rgamma_scaled(a) * (gamma::rgamma_scaled(b) / gamma::rgamma_scaled(c)) * (-e).exp()
}

/// `a + b` and its rounding error (Knuth's two-sum, TAOCP vol. 2, 4.2.2).
#[rustfmt::skip]
fn sum_and_error(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bv = s - a;
    (s, (a - (s - bv)) + (b - bv))
}
