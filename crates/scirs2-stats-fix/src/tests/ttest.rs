//! `scirs2_stats::tests::ttest` with the fix.

use crate::centered::{
    center, exponent, paired_differences, times_power_of_two, to_f64, value_difference,
};
use crate::distributions::student_t::upper_tail;
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::{Float, NumCast};
use scirs2_stats::tests::ttest::{Alternative, TTestResult};

/// How many of the values to use: what `nan_policy` says of NaN.
#[rustfmt::skip]
#[derive(Clone, Copy, PartialEq)]
enum NanPolicy {
    Propagate,
    Raise,
    Omit,
}

#[rustfmt::skip]
impl NanPolicy {
    fn new(name: &str) -> StatsResult<Self> {
        match name {
            "propagate" => Ok(NanPolicy::Propagate),
            "raise" => Ok(NanPolicy::Raise),
            "omit" => Ok(NanPolicy::Omit),
            _ => Err(StatsError::InvalidArgument(format!(
                "Invalid nan_policy: {}. Use 'propagate', 'raise', or 'omit'",
                name
            ))),
        }
    }

    /// The values of a sample as `f64` (exact for `f32` and `f64`).
    fn apply<F: Float>(self, sample: &ArrayView1<F>) -> StatsResult<Vec<f64>> {
        let mut values: Vec<f64> = sample.iter().map(|&v| to_f64(v)).collect();
        match self {
            NanPolicy::Propagate => {}
            NanPolicy::Raise if values.iter().any(|v| v.is_nan()) => {
                return Err(StatsError::InvalidArgument(
                    "Input arrays contain NaN values".to_string(),
                ));
            }
            NanPolicy::Raise => {}
            NanPolicy::Omit => values.retain(|v| !v.is_nan()),
        }
        Ok(values)
    }
}

/// The result of a test whose statistic follows Student's t distribution with `df`
/// degrees of freedom. The p-value is a tail of it, evaluated directly: `1 - cdf` would keep 16
/// digits after the point only, and none of a p-value below 1e-16. An undefined statistic
/// (NaN) has an undefined p-value.
#[rustfmt::skip]
fn t_result<F: Float + std::fmt::Display>(
    statistic: f64,
    df: f64,
    alternative: Alternative,
    info: String,
) -> StatsResult<TTestResult<F>> {
    if df <= 0.0 {
        return Err(StatsError::InvalidArgument(
            "Not enough observations: the degrees of freedom must be positive".to_string(),
        ));
    }
    let tail = upper_tail(statistic.abs(), df);
    let pvalue = match alternative {
        Alternative::TwoSided => 2.0 * tail,
        Alternative::Less if statistic <= 0.0 => tail,
        Alternative::Greater if statistic >= 0.0 => tail,
        _ => 1.0 - tail,
    };
    Ok(TTestResult {
        statistic: from_f64(statistic),
        pvalue: from_f64(pvalue),
        df: from_f64(df),
        alternative,
        info: Some(info),
    })
}

#[rustfmt::skip]
fn from_f64<F: Float>(v: f64) -> F {
    F::from(v).unwrap_or_else(F::nan)
}

/// The statistic of the one-sample test for `n` values, from the distance of their mean to the
/// tested mean and the sum of their squared deviations from the mean. Neither the distance nor
/// the squares need a unit, if they have the same one.
#[rustfmt::skip]
fn one_sample_statistic(distance: f64, squares: f64, n: f64) -> f64 {
    distance / (squares / (n - 1.0) / n).sqrt()
}

/// The statistic and the degrees of freedom of the two-sample test, from the difference of the
/// means and `(n, sum of the squared deviations from the mean)` of each sample, in one unit.
#[rustfmt::skip]
fn two_sample_statistic(difference: f64, samples: [(f64, f64); 2], equal_var: bool) -> (f64, f64) {
    let [(n1, squares1), (n2, squares2)] = samples;
    if equal_var {
        // Student's test: the pooled variance
        let df = n1 + n2 - 2.0;
        let pooled = (squares1 + squares2) / df;
        (difference / (pooled * (1.0 / n1 + 1.0 / n2)).sqrt(), df)
    } else if n1 < 2.0 || n2 < 2.0 {
        // One value has no variance.
        (f64::NAN, 0.0)
    } else {
        // Welch's test: separate variances, with the degrees of freedom of
        // Welch and Satterthwaite
        let v1 = squares1 / (n1 - 1.0) / n1;
        let v2 = squares2 / (n2 - 1.0) / n2;
        let df = if v1 == 0.0 && v2 == 0.0 {
            // Constant samples: the statistic is infinite or undefined for every df.
            1.0
        } else {
            // Shares of the sum, so that no square underflows that matters.
            let (s1, s2) = (v1 / (v1 + v2), v2 / (v1 + v2));
            1.0 / (s1 * s1 / (n1 - 1.0) + s2 * s2 / (n2 - 1.0))
        };
        (difference / (v1 + v2).sqrt(), df)
    }
}

/// The name of the two-sample test.
#[rustfmt::skip]
fn two_sample_name(equal_var: bool) -> &'static str {
    if equal_var {
        "Student's t-test"
    } else {
        "Welch's t-test"
    }
}

/// Perform a one-sample t-test with enhanced options.
///
/// # Arguments
///
/// * `a` - Input data
/// * `popmean` - Population mean for null hypothesis
/// * `alternative` - Alternative hypothesis (default: TwoSided)
/// * `nan_policy` - How to handle NaN values ("propagate", "raise", "omit")
///
/// # Returns
///
/// * A `TTestResult` structure containing detailed test results
#[rustfmt::skip]
pub fn ttest_1samp<F>(
    a: &ArrayView1<F>,
    popmean: F,
    alternative: Alternative,
    nan_policy: &str,
) -> StatsResult<TTestResult<F>>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + NumCast
        + std::marker::Send
        + std::marker::Sync
        + std::fmt::Display
        + 'static
        + scirs2_core::simd_ops::SimdUnifiedOps,
{
    let data = NanPolicy::new(nan_policy)?.apply(a)?;

    // Check if the input array is empty
    if data.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input array cannot be empty".to_string(),
        ));
    }

    let (samples, exponent) = center(&[&data]);
    let sample = &samples[0];
    let (n, squares) = (sample.n, sample.squares_about_mean());
    let distance = sample.mean_minus(to_f64(popmean)).hi;

    let info = format!(
        "mean={}, std_err={}, n={}",
        sample.mean(exponent),
        times_power_of_two((squares / (n - 1.0) / n).sqrt(), exponent),
        data.len()
    );
    t_result(
        one_sample_statistic(distance, squares, n),
        n - 1.0,
        alternative,
        info,
    )
}

/// Perform a two-sample t-test with enhanced options.
///
/// # Arguments
///
/// * `a` - First input data
/// * `b` - Second input data
/// * `equal_var` - Whether to assume equal variances (default: true)
/// * `alternative` - Alternative hypothesis (default: TwoSided)
/// * `nan_policy` - How to handle NaN values ("propagate", "raise", "omit")
///
/// # Returns
///
/// * A `TTestResult` structure containing detailed test results
#[rustfmt::skip]
pub fn ttest_ind<F>(
    a: &ArrayView1<F>,
    b: &ArrayView1<F>,
    equal_var: bool,
    alternative: Alternative,
    nan_policy: &str,
) -> StatsResult<TTestResult<F>>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + NumCast
        + std::marker::Send
        + std::marker::Sync
        + std::fmt::Display
        + 'static
        + scirs2_core::simd_ops::SimdUnifiedOps,
{
    let policy = NanPolicy::new(nan_policy)?;
    let (data_a, data_b) = (policy.apply(a)?, policy.apply(b)?);

    // Check if the input arrays are empty
    if data_a.is_empty() || data_b.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input arrays cannot be empty".to_string(),
        ));
    }

    let (samples, exponent) = center(&[&data_a, &data_b]);
    let (sample_a, sample_b) = (&samples[0], &samples[1]);
    let parts = [sample_a, sample_b].map(|s| (s.n, s.squares_about_mean()));
    let (statistic, df) =
        two_sample_statistic(sample_a.mean_difference(sample_b), parts, equal_var);

    let [std_a, std_b] =
        parts.map(|(n, squares)| times_power_of_two((squares / (n - 1.0)).sqrt(), exponent));
    let info = format!(
        "{}: mean_a={}, mean_b={}, std_a={}, std_b={}, n_a={}, n_b={}",
        two_sample_name(equal_var),
        sample_a.mean(exponent),
        sample_b.mean(exponent),
        std_a,
        std_b,
        data_a.len(),
        data_b.len()
    );
    t_result(statistic, df, alternative, info)
}

/// Perform a paired t-test with enhanced options.
///
/// # Arguments
///
/// * `a` - First input data
/// * `b` - Second input data
/// * `alternative` - Alternative hypothesis (default: TwoSided)
/// * `nan_policy` - How to handle NaN values ("propagate", "raise", "omit")
///
/// # Returns
///
/// * A `TTestResult` structure containing detailed test results
#[rustfmt::skip]
pub fn ttest_rel<F>(
    a: &ArrayView1<F>,
    b: &ArrayView1<F>,
    alternative: Alternative,
    nan_policy: &str,
) -> StatsResult<TTestResult<F>>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + NumCast
        + std::marker::Send
        + std::marker::Sync
        + std::fmt::Display
        + 'static
        + scirs2_core::simd_ops::SimdUnifiedOps,
{
    let policy = NanPolicy::new(nan_policy)?;
    if a.len() != b.len() {
        return Err(StatsError::DimensionMismatch(
            "Input arrays must have the same length for paired t-test".to_string(),
        ));
    }

    // The pairs; "omit" leaves out those with a NaN.
    let (data_a, data_b): (Vec<f64>, Vec<f64>) = a
        .iter()
        .zip(b)
        .map(|(&x, &y)| (to_f64(x), to_f64(y)))
        .filter(|(x, y)| policy != NanPolicy::Omit || !(x.is_nan() || y.is_nan()))
        .unzip();
    if policy == NanPolicy::Raise && data_a.iter().chain(&data_b).any(|v| v.is_nan()) {
        return Err(StatsError::InvalidArgument(
            "Input arrays contain NaN values".to_string(),
        ));
    }

    // Check if we have enough data after NaN handling
    if data_a.is_empty() {
        return Err(StatsError::InvalidArgument(
            "No valid paired data after NaN removal".to_string(),
        ));
    }

    // The one-sample test for a mean difference of 0
    let n = data_a.len() as f64;
    let (distance, squares, exponent) = paired_differences(&data_a, &data_b);

    let mean = |values: &[f64]| {
        let (samples, exponent) = center(&[values]);
        samples[0].mean(exponent)
    };
    let info = format!(
        "Paired t-test: mean_a={}, mean_b={}, mean_diff={}, n_pairs={}",
        mean(&data_a),
        mean(&data_b),
        times_power_of_two(distance, exponent),
        data_a.len()
    );
    t_result(
        one_sample_statistic(distance, squares, n),
        n - 1.0,
        alternative,
        info,
    )
}

/// Calculate a t-test from descriptive statistics (means, standard deviations, and sample sizes).
///
/// # Arguments
///
/// * `mean1` - Mean of first sample
/// * `std1` - Standard deviation of first sample
/// * `nobs1` - Size of first sample
/// * `mean2` - Mean of second sample
/// * `std2` - Standard deviation of second sample
/// * `nobs2` - Size of second sample
/// * `equal_var` - Whether to assume equal variances (default: true)
/// * `alternative` - Alternative hypothesis (default: TwoSided)
///
/// # Returns
///
/// * A `TTestResult` structure containing detailed test results
///
#[rustfmt::skip]
#[allow(clippy::too_many_arguments)]
pub fn ttest_ind_from_stats<F>(
    mean1: F,
    std1: F,
    nobs1: usize,
    mean2: F,
    std2: F,
    nobs2: usize,
    equal_var: bool,
    alternative: Alternative,
) -> StatsResult<TTestResult<F>>
where
    F: Float + NumCast + std::marker::Send + std::marker::Sync + std::fmt::Display + 'static,
{
    // Check if inputs are valid
    if nobs1 == 0 || nobs2 == 0 {
        return Err(StatsError::InvalidArgument(
            "Sample sizes must be positive".to_string(),
        ));
    }

    if std1.is_nan() || std2.is_nan() || mean1.is_nan() || mean2.is_nan() {
        return Err(StatsError::InvalidArgument(
            "Means and standard deviations must not be NaN".to_string(),
        ));
    }

    if std1 < F::zero() || std2 < F::zero() {
        return Err(StatsError::InvalidArgument(
            "Standard deviations must be non-negative".to_string(),
        ));
    }

    // Standard deviations in units of a power of two, so that no square overflows or underflows.
    let (n1, n2) = (nobs1 as f64, nobs2 as f64);
    let [m1, s1, m2, s2] = [mean1, std1, mean2, std2].map(to_f64);
    let units = exponent(s1.max(s2));
    let squares = |n: f64, s: f64| {
        let scaled = times_power_of_two(s, -units);
        (n, (n - 1.0) * (scaled * scaled))
    };
    let (statistic, df) = two_sample_statistic(
        value_difference(m1, m2, units),
        [squares(n1, s1), squares(n2, s2)],
        equal_var,
    );

    let info = format!(
        "{}: mean1={}, mean2={}, std1={}, std2={}, n1={}, n2={}",
        two_sample_name(equal_var),
        mean1,
        mean2,
        std1,
        std2,
        nobs1,
        nobs2
    );
    t_result(statistic, df, alternative, info)
}
