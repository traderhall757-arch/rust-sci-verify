//! The p-value that all correlation coefficients share.

use crate::distributions::student_t::upper_tail_at;

/// The p-value of a correlation with `df` degrees of freedom, from
/// `ratio = r / sqrt(1 - r^2)` (infinite for a perfect correlation): `P(T <= t)` for the
/// alternative "less", `P(T >= t)` for "greater" and `P(|T| >= |t|)` for any other, with
/// `t = ratio * sqrt(df)`. A perfect correlation gives 0 or 1.
///
/// Without degrees of freedom the correlation carries no information about H0, so the
/// p-value is 1. `NaN` stays `NaN`.
#[rustfmt::skip]
pub(super) fn p_value(ratio: f64, df: f64, alternative: &str) -> f64 {
    if df <= 0.0 {
        return 1.0;
    }
    let tail = upper_tail_at(ratio.abs(), ratio * ratio, df);
    let along_r = match alternative {
        "less" => ratio <= 0.0,
        "greater" => ratio >= 0.0,
        _ => return 2.0 * tail,
    };
    if along_r {
        tail
    } else {
        1.0 - tail
    }
}
