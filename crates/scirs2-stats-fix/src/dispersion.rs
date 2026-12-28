//! `scirs2_stats::iqr` with the fix.

use crate::error::{StatsError, StatsResult};
use crate::quantile_simd::{Interpolation, quartile_range};
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::Float;
use std::cmp::Ordering;

/// Compute the interquartile range (IQR) of a dataset.
///
/// The IQR is the difference between the 75th and 25th percentiles of the data.
/// It's a robust measure of dispersion that ignores the tails of the distribution.
///
/// # Arguments
///
/// * `x` - Input data
/// * `interpolation` - Optional interpolation method: "linear" (default), "lower", "higher", "midpoint", or "nearest"
///
/// # Returns
///
/// * The interquartile range
#[rustfmt::skip]
pub fn iqr<F>(x: &ArrayView1<F>, interpolation: Option<&str>) -> StatsResult<F>
where
    F: Float + std::iter::Sum<F> + std::ops::Div<Output = F> + std::fmt::Display,
{
    // Check for empty array
    if x.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Empty array provided".to_string(),
        ));
    }

    // A value that is no number has no place in the order.
    if x.iter().any(|v| v.is_nan()) {
        return Ok(F::nan());
    }

    let mut sorted: Vec<F> = x.iter().cloned().collect();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));

    // An unknown method is taken for "linear", the default.
    let method = interpolation
        .and_then(Interpolation::new)
        .unwrap_or(Interpolation::Linear);
    Ok(quartile_range(sorted.len(), method, |i| sorted[i]))
}
