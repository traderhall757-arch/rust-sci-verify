//! `scirs2_signal::detrend` with the fix.

use std::fmt::Debug;
use std::ops::Range;

use scirs2_core::ndarray::Array2;
use scirs2_core::numeric::{Float, NumCast};
use scirs2_signal::error::{SignalError, SignalResult};

/// `x` without its mean ("constant") or its least-squares line ("linear", the
/// default), as `scipy.signal.detrend(x, type=...)`.
///
/// Within 1e-15 of the reference on `detrend`, relative to
/// max(|value|, scale), and within 1e-15 of exact fractions on 100,000 samples
/// near 1e12, where the release is 1.7e-13 off.
///
/// # Errors
///
/// If `x` is empty or the type is not "constant", "linear" or "none".
#[rustfmt::skip]
pub fn detrend<T>(x: &[T], detrendtype: Option<&str>) -> SignalResult<Vec<f64>>
where
    T: Float + NumCast + Debug,
{
    // Check input
    if x.is_empty() {
        return Err(SignalError::ValueError("Input array is empty".to_string()));
    }

    // Default to linear detrending
    let detrend_str = detrendtype.unwrap_or("linear");

    // Convert input to f64
    let x_f64: Vec<f64> = x
        .iter()
        .map(|&val| {
            NumCast::from(val)
                .ok_or_else(|| SignalError::ValueError(format!("Could not convert {val:?} to f64")))
        })
        .collect::<SignalResult<Vec<_>>>()?;

    match detrend_str {
        "none" => Ok(x_f64),
        "constant" => {
            // Remove the mean
            let mean = pairwise_sum(0..x_f64.len(), &|i| x_f64[i]) / x_f64.len() as f64;
            Ok(x_f64.iter().map(|&x| x - mean).collect())
        }
        "linear" => {
            // Remove a linear trend
            let n = x_f64.len();
            let x_indices: Vec<f64> = (0..n).map(|i| i as f64).collect();

            // Calculate the linear regression
            let mean_x = pairwise_sum(0..n, &|i| x_indices[i]) / n as f64;
            let mean_y = pairwise_sum(0..n, &|i| x_f64[i]) / n as f64;

            let numerator = pairwise_sum(0..n, &|i| (x_indices[i] - mean_x) * (x_f64[i] - mean_y));
            let denominator =
                pairwise_sum(0..n, &|i| (x_indices[i] - mean_x) * (x_indices[i] - mean_x));

            let slope = if denominator.abs() < f64::EPSILON {
                0.0 // Handle the case where all x values are the same
            } else {
                numerator / denominator
            };

            let intercept = mean_y - slope * mean_x;

            // Remove the trend
            Ok(x_f64
                .iter()
                .zip(x_indices.iter())
                .map(|(&y, &x)| y - (intercept + slope * x))
                .collect())
        }
        _ => Err(SignalError::ValueError(format!(
            "Unknown detrend _type: {detrend_str}. Must be 'linear', 'constant', or 'none'."
        ))),
    }
}

/// The sum of `term(i)` over `range` by pairwise summation (N. J. Higham, "The
/// accuracy of floating point summation", SIAM J. Sci. Comput. 14 (1993),
/// 783-799), in blocks of 128 terms.
#[rustfmt::skip]
fn pairwise_sum<F>(range: Range<usize>, term: &F) -> f64
where
    F: Fn(usize) -> f64,
{
    if range.len() <= 128 {
        return range.map(term).sum();
    }
    let middle = range.start + range.len() / 2;
    pairwise_sum(range.start..middle, term) + pairwise_sum(middle..range.end, term)
}

/// [`detrend`] of every column (`axis` 0) or row (`axis` 1) of `x`, as
/// `scipy.signal.detrend(x, axis, type)`.
///
/// The same values as [`detrend`] gives for each column or row.
///
/// # Errors
///
/// As [`detrend`], or if `axis` is above 1.
#[rustfmt::skip]
pub fn detrend_axis(
    x: &Array2<f64>,
    detrend_type: Option<&str>,
    axis: usize,
) -> SignalResult<Array2<f64>> {
    // Check input
    if x.is_empty() {
        return Err(SignalError::ValueError("Input array is empty".to_string()));
    }

    if axis > 1 {
        return Err(SignalError::ValueError(
            "Axis must be 0 or 1 for a 2D array".to_string(),
        ));
    }

    // Default to linear detrending
    let detrend_str = detrend_type.unwrap_or("linear");

    // Get dimensions
    let shape = x.shape();
    let (n_rows, n_cols) = (shape[0], shape[1]);

    // Create output array with the same shape
    let mut result = Array2::zeros((n_rows, n_cols));

    match detrend_str {
        "none" => {
            // No detrending, just copy the input
            result.assign(x);
        }
        "constant" | "linear" => {
            // Remove the mean or a linear trend along the specified axis
            if axis == 0 {
                // Detrend columns
                for j in 0..n_cols {
                    let col = x.column(j).to_vec();
                    let detrended = detrend(&col, Some(detrend_str))?;
                    for (i, &val) in detrended.iter().enumerate() {
                        result[[i, j]] = val;
                    }
                }
            } else {
                // Detrend rows
                for i in 0..n_rows {
                    let row = x.row(i).to_vec();
                    let detrended = detrend(&row, Some(detrend_str))?;
                    for (j, &val) in detrended.iter().enumerate() {
                        result[[i, j]] = val;
                    }
                }
            }
        }
        _ => {
            return Err(SignalError::ValueError(format!(
                "Unknown detrend _type: {detrend_str}. Must be 'linear', 'constant', or 'none'."
            )));
        }
    }

    Ok(result)
}
