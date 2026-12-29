//! Quantiles of the gamma and the chi-square distribution.

// The patch gives the release's `standard_quantile` this name.
use scirs2_core::numeric::gammainc::{ln_gamma_prefix, standard_quantile as quantile_by_tails};

/// Tail probabilities below this may have lost digits, next to the smallest double.
#[rustfmt::skip]
const SMALL_TAIL: f64 = 1e-290;

/// `P(a, z) / (z^a e^{-z} / Γ(a))` by its power series, whose terms are
/// positive (DLMF 8.7.1).
#[rustfmt::skip]
fn lower_ratio(a: f64, z: f64) -> f64 {
    let (mut term, mut sum, mut n) = (1.0 / a, 0.0, a);
    while term >= 1e-17 * sum {
        sum += term;
        n += 1.0;
        term *= z / n;
    }
    sum
}

/// `Q(a, z) / (z^a e^{-z} / Γ(a))` for `z` far above `a`, by its continued
/// fraction (DLMF 8.9.2, in the even form) from the inside: 60 levels are far
/// more than a tail below [`SMALL_TAIL`] needs.
#[rustfmt::skip]
fn upper_ratio(a: f64, z: f64) -> f64 {
    let mut rest = 0.0;
    for k in (1..=60).rev() {
        let k = f64::from(k);
        rest = k * (k - a) / (z + 2.0 * k + 1.0 - a - rest);
    }
    1.0 / (z + 1.0 - a - rest)
}

/// Standardized Gamma(a, 1) quantile.
///
/// `p` and `q` are the lower and upper tail probabilities of the target point
/// (`p + q = 1`, both in `(0, 1)`); the smaller of the two must be the exactly
/// known one: it is the one the iteration matches, so an upper-tail quantile
/// for `q = 1e-12` is solved from `q` itself and not from the rounded
/// `1 - q`.
///
/// The iteration compares the tail with its target. A
/// tail that is no normal number has few digits, so below [`SMALL_TAIL`] two
/// steps of Newton's method with the logarithm of the tail follow, which
/// has them all.
#[rustfmt::skip]
pub fn standard_quantile(a: f64, p: f64, q: f64) -> f64 {
    let mut z = quantile_by_tails(a, p, q);
    let target = p.min(q);
    // Below the smallest normal number the quantile comes from a formula in logarithms.
    if !(target <= SMALL_TAIL && z.is_normal()) {
        return z;
    }
    // Quadratic convergence from three or more digits: two steps are enough.
    for _ in 0..2 {
        // The tail over z^a e^{-z} / Γ(a), which is the inverse of the
        // derivative of its logarithm by ln z.
        let ratio = if p <= q {
            lower_ratio(a, z)
        } else {
            -upper_ratio(a, z)
        };
        let residual = ln_gamma_prefix(a, z) + ratio.abs().ln() - target.ln();
        z *= (-residual * ratio).exp();
    }
    z
}

/// Inverse of `gammainc` in `x`: the `x >= 0` with `P(a, x) = p`.
///
/// `p = 0` gives 0 and `p = 1` gives `inf`; NaN for `a <= 0`, `p` outside
/// `[0, 1]` and NaN arguments. For `p` close to 1 use [`gammainccinv`] with
/// the upper-tail probability, which `1 - p` cannot represent.
#[rustfmt::skip]
pub fn gammaincinv(a: f64, p: f64) -> f64 {
    if a.is_nan() || p.is_nan() || a <= 0.0 || !(0.0..=1.0).contains(&p) || a.is_infinite() {
        return f64::NAN;
    }
    standard_quantile(a, p, 1.0 - p)
}

/// Inverse of `gammaincc` in `x`: the `x >= 0` with `Q(a, x) = q`.
///
/// `q = 1` gives 0 and `q = 0` gives `inf`; NaN for `a <= 0`, `q` outside
/// `[0, 1]` and NaN arguments. `q` is used as it is — the solver never forms
/// `1 - q` for a small `q`.
#[rustfmt::skip]
pub fn gammainccinv(a: f64, q: f64) -> f64 {
    if a.is_nan() || q.is_nan() || a <= 0.0 || !(0.0..=1.0).contains(&q) || a.is_infinite() {
        return f64::NAN;
    }
    standard_quantile(a, 1.0 - q, q)
}

/// Chi-square quantile: the `x` with `P(X <= x) = p` for `df > 0`
/// (`2 · gammaincinv(df / 2, p)`; NaN for `df <= 0`, `p` outside `[0, 1]`
/// and NaN arguments). For `p` close to 1 use [`chi2_isf`] with the
/// upper-tail probability.
///
/// ```
/// use scirs2_core::numeric::gammainc::chi2_ppf;
/// // mpmath root of P(5, x / 2) = 0.5: 9.34181776559196744...
/// assert!((chi2_ppf(0.5, 10.0) / 9.341817765591967 - 1.0).abs() < 1e-13);
/// ```
#[rustfmt::skip]
pub fn chi2_ppf(p: f64, df: f64) -> f64 {
    if df.is_nan() || df <= 0.0 {
        return f64::NAN;
    }
    2.0 * gammaincinv(0.5 * df, p)
}

/// Chi-square upper-tail quantile (critical value): the `x` with
/// `P(X > x) = q` for `df > 0` (`2 · gammainccinv(df / 2, q)`; NaN for
/// `df <= 0`, `q` outside `[0, 1]` and NaN arguments). Accurate for `q` down
/// to 1e-300.
///
/// ```
/// use scirs2_core::numeric::gammainc::chi2_isf;
/// // mpmath roots of Q(1/2, x / 2) = 0.05 and Q(2, x / 2) = 1e-30:
/// // 3.84145882069412595... and 146.773663446050442...
/// assert!((chi2_isf(0.05, 1.0) / 3.841458820694126 - 1.0).abs() < 1e-13);
/// assert!((chi2_isf(1e-30, 4.0) / 146.77366344605044 - 1.0).abs() < 1e-13);
/// ```
#[rustfmt::skip]
pub fn chi2_isf(q: f64, df: f64) -> f64 {
    if df.is_nan() || df <= 0.0 {
        return f64::NAN;
    }
    2.0 * gammainccinv(0.5 * df, q)
}
