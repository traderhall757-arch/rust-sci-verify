//! `scirs2_stats::tests::anova` with the fix.

use super::studentized_range::upper_tail;
use crate::centered::{Sample, center, center_groups, times_power_of_two, to_f64};
use crate::error::{StatsError, StatsResult};
use scirs2_core::arithmetic::DoubleDouble;
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::{Float, NumCast};
use scirs2_stats::distributions::f;
use scirs2_stats::tests::anova::{AnovaResult, TukeyHSDResult};
use std::fmt::Debug;

/// Perform a one-way ANOVA test.
///
/// # Arguments
///
/// * `groups` - A slice of arrays, where each array contains the data for a group
///
/// # Returns
///
/// * An `AnovaResult` struct containing the test statistics
#[rustfmt::skip]
pub fn one_way_anova<F>(groups: &[&ArrayView1<F>]) -> StatsResult<AnovaResult<F>>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + NumCast
        + Debug
        + std::fmt::Display
        + scirs2_core::simd_ops::SimdUnifiedOps,
{
    // Check if there are at least two groups
    if groups.len() < 2 {
        return Err(StatsError::InvalidArgument(
            "At least two groups are required for ANOVA".to_string(),
        ));
    }

    // Check if any group is empty
    for (i, group) in groups.iter().enumerate() {
        if group.is_empty() {
            return Err(StatsError::InvalidArgument(format!(
                "Group {} is empty",
                i + 1
            )));
        }
    }

    // Calculate the total number of observations
    let n_total = groups.iter().map(|group| group.len()).sum::<usize>();

    // Check if there's enough data for the analysis
    if n_total <= groups.len() {
        return Err(StatsError::InvalidArgument(
            "Not enough data for ANOVA (need more observations than groups)".to_string(),
        ));
    }

    let (samples, exponent) = centered(groups, center_groups);

    // The sums of squares, with the means taken relative to the first value, in one unit
    let (mut sum, mut squares) = (DoubleDouble::ZERO, DoubleDouble::ZERO);
    for sample in &samples {
        let distance = sample.mean_minus(samples[0].first);
        sum = sum + distance.mul_f64(sample.n);
        squares = squares + distance.square().mul_f64(sample.n);
    }
    let ss_treatment = (squares - sum.square() / DoubleDouble::new(n_total as f64))
        .hi
        .max(0.0);
    let ss_error = squares_within(&samples);

    // Degrees of freedom
    let df_treatment = groups.len() - 1;
    let df_error = n_total - groups.len();

    // Mean squares
    let ms_treatment = ss_treatment / df_treatment as f64;
    let ms_error = ss_error / df_error as f64;

    // F-statistic
    let f_statistic = ms_treatment / ms_error;

    // The upper tail of the F-distribution, evaluated directly (not `1 - cdf`)
    let p_value = f(df_treatment as f64, df_error as f64, 0.0, 1.0)?.sf(f_statistic);

    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    let unscaled = |v: f64| {
        convert(times_power_of_two(
            times_power_of_two(v, exponent),
            exponent,
        ))
    };
    Ok(AnovaResult {
        f_statistic: convert(f_statistic),
        p_value: convert(p_value),
        df_treatment,
        df_error,
        ss_treatment: unscaled(ss_treatment),
        ss_error: unscaled(ss_error),
        ms_treatment: unscaled(ms_treatment),
        ms_error: unscaled(ms_error),
        ss_total: unscaled(ss_treatment + ss_error),
    })
}

/// The groups as samples in one unit, and its exponent, by [`center`] or [`center_groups`].
#[rustfmt::skip]
fn centered<F: Float>(
    groups: &[&ArrayView1<F>],
    center: impl Fn(&[&[f64]]) -> (Vec<Sample>, i32),
) -> (Vec<Sample>, i32) {
    let values: Vec<Vec<f64>> = groups
        .iter()
        .map(|group| group.iter().map(|&v| to_f64(v)).collect())
        .collect();
    center(&values.iter().map(Vec::as_slice).collect::<Vec<_>>())
}

/// The sum of the squared deviations of all values from the means of their groups.
#[rustfmt::skip]
fn squares_within(samples: &[Sample]) -> f64 {
    samples.iter().map(Sample::squares_about_mean).sum()
}

/// Perform Tukey's HSD (Honestly Significant Difference) post-hoc test.
///
/// This test is used after ANOVA to determine which specific groups' means are
/// different from each other. The p-values are upper tails of the studentized range
/// distribution, for any number of groups, with Kramer's standard error for groups of
/// different sizes. A difference is significant if its p-value is below `alpha`.
///
/// # Arguments
///
/// * `groups` - A slice of arrays, where each array contains the data for a group
/// * `alpha` - Significance level (e.g., 0.05)
///
/// # Returns
///
/// * A vector of tuples, each containing (group1_index, group2_index, mean_difference, p_value, significant)
#[rustfmt::skip]
pub fn tukey_hsd<F>(groups: &[&ArrayView1<F>], alpha: F) -> StatsResult<TukeyHSDResult<F>>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + NumCast
        + Debug
        + std::fmt::Display
        + scirs2_core::simd_ops::SimdUnifiedOps,
{
    // Check if there are at least two groups
    if groups.len() < 2 {
        return Err(StatsError::InvalidArgument(
            "At least two groups are required for Tukey's HSD".to_string(),
        ));
    }

    let level = to_f64(alpha);
    if !(level > 0.0 && level < 1.0) {
        return Err(StatsError::InvalidArgument(
            "Alpha must be between 0 and 1".to_string(),
        ));
    }

    // One-way ANOVA first: it checks the groups and gives the degrees of freedom of the error
    let df_error = one_way_anova(groups)?.df_error as f64;
    // In units of the spread for the statistic, and of the differences between the groups for these
    let (samples, _) = centered(groups, center);
    let (apart, exponent) = centered(groups, center_groups);
    let ms_error = squares_within(&samples) / df_error;

    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    let mut results = Vec::new();

    // Compare each pair of groups
    for (i, first) in samples.iter().enumerate() {
        for (j, second) in samples.iter().enumerate().skip(i + 1) {
            let difference = first.mean_difference(second).abs();

            // Tukey's q statistic, with the standard error of Kramer for groups of different sizes
            let std_error = (0.5 * ms_error * (1.0 / first.n + 1.0 / second.n)).sqrt();
            let p_value = upper_tail(difference / std_error, groups.len(), df_error);

            results.push((
                i,
                j,
                convert(times_power_of_two(
                    apart[i].mean_difference(&apart[j]).abs(),
                    exponent,
                )),
                convert(p_value),
                p_value < level,
            ));
        }
    }

    Ok(results)
}
