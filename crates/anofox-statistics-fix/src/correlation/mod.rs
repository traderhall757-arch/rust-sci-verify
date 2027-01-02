//! The results of the correlation tests, and stand-ins for the unchanged private functions that the copied
//! ones call.

pub(crate) mod kendall;
pub(crate) mod pearson;
pub(crate) mod spearman;

pub(crate) use anofox_statistics::correlation::{
    CorrelationConfInt, CorrelationMethod, CorrelationResult, KendallVariant,
};

use crate::error::Result;
use crate::utils::dist::{inv_or_nan, Normal};
use crate::utils::students_t::tail_at;

/// The number of pairs, or the error for samples that the tests do not take: the release's, whose
/// check the patch does not change.
pub(crate) fn validate_correlation_input(x: &[f64], y: &[f64]) -> Result<usize> {
    anofox_statistics::correlation::pearson(x, y, None).map(|r| r.n)
}

/// How many pairs of points are concordant, discordant, tied in `x`, tied in `y` and tied in both, one by
/// one. The release sorts instead (Knight 1966), for the same whole numbers.
pub(crate) fn count_pairs(x: &[f64], y: &[f64]) -> (usize, usize, usize, usize, usize) {
    let mut counts = (0, 0, 0, 0, 0);
    for (j, (xj, yj)) in x.iter().zip(y).enumerate() {
        for (xi, yi) in x.iter().zip(y).take(j) {
            let (same_x, same_y) = (xi == xj, yi == yj);
            counts.2 += usize::from(same_x);
            counts.3 += usize::from(same_y);
            counts.4 += usize::from(same_x && same_y);
            if !same_x && !same_y {
                if xi.total_cmp(xj) == yi.total_cmp(yj) {
                    counts.0 += 1;
                } else {
                    counts.1 += 1;
                }
            }
        }
    }
    counts
}

/// How often each value occurs.
fn groups(data: &[f64]) -> Vec<f64> {
    let mut sorted = data.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted
        .chunk_by(|a, b| a == b)
        .map(|g| g.len() as f64)
        .collect()
}

/// The number of different values.
pub(crate) fn count_unique(data: &[f64]) -> usize {
    groups(data).len()
}

/// The sums of t (t - 1) (2 t + 5), t (t - 1) and t (t - 1) (t - 2) over the groups of t equal values.
pub(crate) fn tie_sums(data: &[f64]) -> (f64, f64, f64) {
    let groups = groups(data);
    let sum = |f: fn(f64) -> f64| groups.iter().map(|t| t * (t - 1.0) * f(*t)).sum();
    (sum(|t| 2.0 * t + 5.0), sum(|_| 1.0), sum(|t| t - 2.0))
}

/// The result of the test for no correlation from the coefficient `r` and
/// `ratio = r / sqrt(1 - r^2)` (from `centered::correlation`): `t = ratio sqrt(n - 2)` with `n - 2`
/// degrees of freedom. With `None`, where the coefficient is undefined because a
/// sample is constant, every number is NaN.
pub(crate) fn coefficient_result(
    coefficient: Option<(f64, f64)>,
    n: usize,
    conf_level: Option<f64>,
    method: CorrelationMethod,
) -> CorrelationResult {
    let df = (n - 2) as f64;
    let (r, ratio) = coefficient.unwrap_or((f64::NAN, f64::NAN));
    CorrelationResult {
        estimate: r,
        statistic: ratio * df.sqrt(),
        df: Some(df),
        p_value: 2.0 * tail_at(ratio.abs(), df),
        conf_int: conf_level
            .filter(|_| coefficient.is_some())
            .map(|level| fisher_z_confidence_interval(ratio, n, level)),
        method,
        n,
    }
}

/// Compute confidence interval for correlation using Fisher's z-transformation.
///
/// Fisher's z = arctanh(r) = arsinh(ratio) with ratio = r / sqrt(1 - r^2), which keeps its digits
/// next to |r| = 1
/// SE(z) = 1 / sqrt(n-3)
/// CI for z: z ± z_alpha/2 * SE(z)
/// Transform back: r = tanh(z)
fn fisher_z_confidence_interval(ratio: f64, n: usize, conf_level: f64) -> CorrelationConfInt {
    let z = ratio.asinh();

    // Standard error of z
    let se_z = 1.0 / ((n - 3) as f64).sqrt();

    // Get z critical value
    let alpha = 1.0 - conf_level;
    let z_crit = inv_or_nan(&Normal::standard(), 1.0 - alpha / 2.0);

    // A perfect correlation has an interval of one point, also for n = 3 with its infinite margin.
    let limit = |margin: f64| {
        if z.is_infinite() {
            z.signum()
        } else {
            (z + margin).tanh()
        }
    };
    CorrelationConfInt {
        lower: limit(-z_crit * se_z),
        upper: limit(z_crit * se_z),
        conf_level,
    }
}

#[cfg(test)]
mod tests {
    use super::count_pairs;

    #[test]
    fn every_kind_of_pair_is_counted() {
        // In turn: up, tied in x, tied in y, up and down; the last two points are equal.
        let (x, y) = ([1.0, 2.0, 2.0, 0.0, 0.0], [1.0, 2.0, 3.0, 3.0, 3.0]);
        assert_eq!(count_pairs(&x, &y), (2, 4, 2, 3, 1));
    }
}
