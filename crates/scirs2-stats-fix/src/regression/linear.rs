//! `scirs2_stats::linregress` with the fix.

use crate::centered::{line, to_f64};
use crate::distributions::student_t::upper_tail_at;
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::Float;

/// Perform simple linear regression analysis on 1D data.
///
/// This function calculates the slope, intercept, r-value, p-value, and
/// standard error from a set of (x,y) data pairs.
///
/// # Arguments
///
/// * `x` - Independent variable data (must be same length as y)
/// * `y` - Dependent variable data (must be same length as x)
///
/// # Returns
///
/// A tuple containing:
/// * slope - The slope of the regression line
/// * intercept - The y-intercept of the regression line
/// * r - The correlation coefficient
/// * p - The two-sided p-value for a hypothesis test with null hypothesis that the slope is zero
/// * stderr - The standard error of the estimated slope
#[rustfmt::skip]
pub fn linregress<F>(x: &ArrayView1<F>, y: &ArrayView1<F>) -> StatsResult<(F, F, F, F, F)>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + std::fmt::Debug
        + 'static
        + std::fmt::Display
        + Send
        + Sync,
{
    // Check input dimensions
    if x.len() != y.len() {
        return Err(StatsError::DimensionMismatch(format!(
            "Input x has length {} but y has length {}",
            x.len(),
            y.len()
        )));
    }

    let n = x.len();

    // We need at least 2 data points for regression
    if n < 2 {
        return Err(StatsError::InvalidArgument(
            "At least 2 data points are required for linear regression".to_string(),
        ));
    }

    let [x, y] = [x, y].map(|v| v.iter().map(|&v| to_f64(v)).collect::<Vec<f64>>());

    // If there's no variation in x, we can't perform regression
    let Some(line) = line(&x, &y) else {
        return Err(StatsError::ComputationError(
            "No variation in input x (x values are all identical)".to_string(),
        ));
    };

    // Two-sided p-value of the slope, from the t-distribution with n - 2 degrees of freedom
    // of t = r * sqrt(df) / sqrt(1 - r^2). Without degrees of freedom there is no test.
    let df = (n - 2) as f64;
    let p_value = if df > 0.0 {
        2.0 * upper_tail_at(line.ratio.abs(), line.ratio * line.ratio, df)
    } else {
        1.0
    };

    let [slope, intercept, r, p_value, std_err] = [
        line.slope,
        line.intercept,
        line.r,
        p_value,
        line.slope_error(df),
    ]
    .map(|v| F::from(v).unwrap_or_else(F::nan));

    Ok((slope, intercept, r, p_value, std_err))
}
