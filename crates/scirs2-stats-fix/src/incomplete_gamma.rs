//! `scirs2_stats`'s new module for the gamma density, tails and quantile next to the smallest numbers.

use scirs2_core::numeric::gammainc::{
    ln_gamma_prefix, regularized_gamma, standard_density, standard_quantile,
};

/// Whether `z` is so small that `z^(a - 1)` is far below the smallest double. scirs2-core
/// takes the logarithm of `z / a` for these shapes, whose conversion to an integer overflows at 0.
#[rustfmt::skip]
fn vanishes(a: f64, z: f64) -> bool {
    a >= 10.0 && z > 0.0 && z / a == 0.0
}

/// The density of the gamma distribution with shape `a` and scale 1 at `z`.
#[rustfmt::skip]
pub(crate) fn density(a: f64, z: f64) -> f64 {
    if vanishes(a, z) {
        0.0
    } else {
        standard_density(a, z)
    }
}

/// The lower and the upper tail, `P(a, z)` and `Q(a, z)`.
#[rustfmt::skip]
pub(crate) fn tails(a: f64, z: f64) -> (f64, f64) {
    if vanishes(a, z) {
        (0.0, 1.0)
    } else {
        regularized_gamma(a, z)
    }
}

/// Tail probabilities below this may have lost digits, next to the smallest double.
#[rustfmt::skip]
const SMALL: f64 = 1e-290;

/// The quantile of the gamma distribution with shape `a` and scale 1 for the tail probabilities `p` and
/// `q = 1 - p`, of which the smaller one must be exact.
///
/// `standard_quantile` compares the tail itself with its target. Where that is no normal number it
/// has few digits, so there Newton's method goes on with its logarithm.
#[rustfmt::skip]
pub(crate) fn quantile(a: f64, p: f64, q: f64) -> f64 {
    let mut z = standard_quantile(a, p, q);
    let target = p.min(q);
    // Below the smallest normal number the quantile comes from a formula in logarithms.
    if !(target > 0.0 && target < SMALL && z.is_normal()) {
        return z;
    }
    // Quadratic convergence from three or more digits: two steps are enough.
    for _ in 0..2 {
        // The tail over z^a e^-z / Gamma(a), which is the inverse of the derivative of its
        // logarithm by ln z.
        let ratio = if p < q {
            lower_ratio(a, z)
        } else {
            -upper_ratio(a, z)
        };
        let residual = ln_gamma_prefix(a, z) + ratio.abs().ln() - target.ln();
        z *= (-residual * ratio).exp();
    }
    z
}

/// `P(a, z) / (z^a e^-z / Gamma(a))` by its power series, whose terms are positive (DLMF 8.7.1).
#[rustfmt::skip]
fn lower_ratio(a: f64, z: f64) -> f64 {
    let (mut term, mut sum, mut n) = (1.0 / a, 0.0, a);
    while term > 1e-17 * sum {
        sum += term;
        n += 1.0;
        term *= z / n;
    }
    sum
}

/// `Q(a, z) / (z^a e^-z / Gamma(a))` for `z` far above `a`, by its continued fraction (DLMF 8.9.2, in the even form)
/// from the inside: 60 levels are far more than a tail below [`SMALL`] needs.
#[rustfmt::skip]
fn upper_ratio(a: f64, z: f64) -> f64 {
    let mut rest = 0.0;
    for k in (1..=60).rev() {
        let k = f64::from(k);
        rest = k * (k - a) / (z + 2.0 * k + 1.0 - a - rest);
    }
    1.0 / (z + 1.0 - a - rest)
}
