//! `scirs2_stats::dagostino_k2` and `scirs2_stats::ks_2samp` with the fix.

use crate::centered::{central_power_sums, to_f64};
use crate::error::{StatsError, StatsResult};
use crate::nonparametric::{ks_distances, ks_two_sample_p_value};
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::gammainc::chi2_sf;
use scirs2_core::numeric::{Float, NumCast};

/// Performs D'Agostino's K-squared test for normality.
///
/// This test combines skewness and kurtosis to produce an omnibus test of normality.
///
/// # Arguments
///
/// * `x` - Input data array
///
/// # Returns
///
/// A tuple containing the test statistic (K²) and p-value
#[rustfmt::skip]
pub fn dagostino_k2<F>(x: &ArrayView1<F>) -> StatsResult<(F, F)>
where
    F: Float + std::iter::Sum<F> + std::ops::Div<Output = F> + NumCast + std::fmt::Display,
{
    // Check if the input array is empty
    if x.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input array cannot be empty".to_string(),
        ));
    }

    // Need a decent sample size for reliable results
    if x.len() < 20 {
        return Err(StatsError::InvalidArgument(
            "Sample size must be at least 20 for the D'Agostino K² test".to_string(),
        ));
    }

    // Skewness g1 and kurtosis b2 from the sums of the powers of the deviations from the mean
    let values: Vec<f64> = x.iter().map(|&v| to_f64(v)).collect();
    let [squares, cubes, fourths] = central_power_sums(&values, 1);
    if squares == 0.0 {
        return Err(StatsError::InvalidArgument(
            "Sample has zero variance".to_string(),
        ));
    }
    let n = values.len() as f64;
    let g1 = (cubes / squares) * (n / squares).sqrt();
    let b2 = n * (fourths / squares) / squares;

    // Combine the test statistics into the omnibus test, chi-square with 2 degrees of freedom
    let (z1, z2) = (skewness_score(g1, n), kurtosis_score(b2, n));
    let k2 = z1 * z1 + z2 * z2;
    let p_value = chi2_sf(k2, 2.0);

    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    Ok((convert(k2), convert(p_value)))
}

/// The skewness `g1` of `n` values as a standard normal variable (D'Agostino, Biometrika 57 (1970) 679-681).
#[rustfmt::skip]
fn skewness_score(g1: f64, n: f64) -> f64 {
    let y = g1 * ((n + 1.0) * (n + 3.0) / (6.0 * (n - 2.0))).sqrt();
    let beta2 = 3.0 * (n * n + 27.0 * n - 70.0) * (n + 1.0) * (n + 3.0)
        / ((n - 2.0) * (n + 5.0) * (n + 7.0) * (n + 9.0));
    let omega2 = (2.0 * (beta2 - 1.0)).sqrt() - 1.0;
    let delta = 1.0 / (0.5 * omega2.ln()).sqrt();
    let alpha = (2.0 / (omega2 - 1.0)).sqrt();
    delta * (y / alpha).asinh()
}

/// The kurtosis `b2` of `n` values as a standard normal variable (Anscombe and Glynn, Biometrika 70 (1983)
/// 227-234).
#[rustfmt::skip]
fn kurtosis_score(b2: f64, n: f64) -> f64 {
    let mean = 3.0 * (n - 1.0) / (n + 1.0);
    let variance =
        24.0 * n * (n - 2.0) * (n - 3.0) / ((n + 1.0) * (n + 1.0) * (n + 3.0) * (n + 5.0));
    let x = (b2 - mean) / variance.sqrt();
    // The skewness of b2, and the degrees of freedom of the chi-square distribution that shares it
    let skewness = 6.0 * (n * n - 5.0 * n + 2.0) / ((n + 7.0) * (n + 9.0))
        * (6.0 * (n + 3.0) * (n + 5.0) / (n * (n - 2.0) * (n - 3.0))).sqrt();
    let a = 6.0 + 8.0 / skewness * (2.0 / skewness + (1.0 + 4.0 / (skewness * skewness)).sqrt());
    let ratio = (1.0 - 2.0 / a) / (1.0 + x * (2.0 / (a - 4.0)).sqrt());
    (1.0 - 2.0 / (9.0 * a) - ratio.cbrt()) / (2.0 / (9.0 * a)).sqrt()
}

/// Performs the Kolmogorov-Smirnov two-sample test.
///
/// The Kolmogorov-Smirnov two-sample test tests the null hypothesis that
/// two samples come from the same distribution, without making any assumptions
/// about what that common distribution is.
///
/// # Arguments
///
/// * `x` - First sample
/// * `y` - Second sample
/// * `alternative` - The alternative hypothesis, one of "two-sided" (default),
///   "less" (the CDF of x lies below that of y), or "greater" (the CDF of x lies
///   above that of y)
///
/// # Returns
///
/// A tuple containing the test statistic (D) and p-value
#[rustfmt::skip]
pub fn ks_2samp<F>(x: &ArrayView1<F>, y: &ArrayView1<F>, alternative: &str) -> StatsResult<(F, F)>
where
    F: Float + std::iter::Sum<F> + std::ops::Div<Output = F> + NumCast + std::fmt::Display,
{
    // Check if the arrays are empty
    if x.is_empty() {
        return Err(StatsError::InvalidArgument(
            "First sample array cannot be empty".to_string(),
        ));
    }
    if y.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Second sample array cannot be empty".to_string(),
        ));
    }

    // Validate alternative parameter
    match alternative {
        "two-sided" | "less" | "greater" => {}
        _ => {
            return Err(StatsError::InvalidArgument(format!(
                "Invalid alternative hypothesis: {}. Use 'two-sided', 'less', or 'greater'",
                alternative
            )));
        }
    }

    let [xs, ys] = [x, y].map(|v| v.iter().map(|&v| to_f64(v)).collect::<Vec<f64>>());
    let (x_above, y_above) = ks_distances(&xs, &ys);
    let d = match alternative {
        // The distribution function of x lies below that of y: x tends to have the larger values
        "less" => y_above,
        // The distribution function of x lies above that of y: x tends to have the smaller values
        "greater" => x_above,
        _ => x_above.max(y_above),
    };
    let p = ks_two_sample_p_value(d, xs.len(), ys.len(), alternative);

    let convert = |v| F::from(v).unwrap_or_else(F::nan);
    Ok((convert(d), convert(p)))
}
