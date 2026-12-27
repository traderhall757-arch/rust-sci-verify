//! `scirs2_stats::skew` and `kurtosis` with the fix.

use crate::centered::{central_power_sums, to_f64};
use crate::error::{StatsError, StatsResult};
use crate::error_standardization::ErrorMessages;
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::Float;
use scirs2_core::simd_ops::SimdUnifiedOps;

/// Compute the skewness of a data set.
///
/// # Arguments
///
/// * `x` - Input data
/// * `bias` - Whether to use the biased estimator (if false, applies correction for sample bias)
/// * `workers` - Number of threads to use for parallel computation (None for automatic selection)
///
/// # Returns
///
/// * The skewness of the data
#[rustfmt::skip]
pub fn skew<F>(x: &ArrayView1<F>, bias: bool, workers: Option<usize>) -> StatsResult<F>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + std::fmt::Display
        + Send
        + Sync
        + SimdUnifiedOps,
{
    if x.is_empty() {
        return Err(ErrorMessages::empty_array("x"));
    }

    if x.len() < 3 {
        return Err(ErrorMessages::insufficientdata(
            "skewness calculation",
            3,
            x.len(),
        ));
    }

    // The sums are formed in units of the spread of the data and relative to their exact mean, so
    // that neither the size of the data nor their distance from 0 costs digits.
    let values: Vec<f64> = x.iter().map(|&v| to_f64(v)).collect();
    let [squares, cubes, _] = central_power_sums(&values, workers.unwrap_or(1));

    // Formula: g1 = (Σ(x-μ)³/n) / (Σ(x-μ)²/n)^(3/2), which is 0 / 0 (NaN) for constant data
    let n = x.len() as f64;
    let skew = F::from((cubes / squares) * (n / squares).sqrt()).unwrap_or_else(F::nan);

    if !bias && x.len() > 2 {
        // Apply correction for sample bias
        // The bias correction factor for skewness is sqrt(n(n-1))/(n-2)
        let n_f = F::from(x.len() as f64).expect("Operation failed");
        let sqrt_term = (n_f * (n_f - F::one())).sqrt();
        let correction =
            sqrt_term / (n_f - F::from(2.0).expect("Failed to convert constant to float"));
        Ok(skew * correction)
    } else {
        Ok(skew)
    }
}

/// Compute the kurtosis of a data set.
///
/// # Arguments
///
/// * `x` - Input data
/// * `fisher` - Whether to use Fisher's (True) or Pearson's (False) definition.
///   Fisher's definition subtracts 3 from the result, giving 0.0 for a normal distribution.
/// * `bias` - Whether to use the biased estimator (True) or apply correction for sample bias (False)
/// * `workers` - Number of threads to use for parallel computation (None for automatic selection)
///
/// # Returns
///
/// * The kurtosis of the data
#[rustfmt::skip]
pub fn kurtosis<F>(
    x: &ArrayView1<F>,
    fisher: bool,
    bias: bool,
    workers: Option<usize>,
) -> StatsResult<F>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + std::fmt::Display
        + Send
        + Sync
        + SimdUnifiedOps,
{
    if x.is_empty() {
        return Err(ErrorMessages::empty_array("x"));
    }

    if x.len() < 4 {
        return Err(ErrorMessages::insufficientdata(
            "kurtosis calculation",
            4,
            x.len(),
        ));
    }

    // The sums are formed as for `skew`.
    let values: Vec<f64> = x.iter().map(|&v| to_f64(v)).collect();
    let [squares, _, fourths] = central_power_sums(&values, workers.unwrap_or(1));

    if squares == 0.0 {
        return Err(StatsError::DomainError(
            "Standard deviation is zero, kurtosis undefined".to_string(),
        ));
    }

    // Calculate kurtosis
    // Formula: g2 = [n(n+1)/(n-1)(n-2)(n-3)] * [(Σ(x-μ)⁴)/σ⁴] - [3(n-1)²/((n-2)(n-3))]
    // where σ⁴ = (Σ(x-μ)²)²/n²

    // Pearson's kurtosis
    let n = x.len() as f64;
    let mut k = n * (fourths / squares) / squares;
    if !bias {
        k = ((n + 1.0) * k - 3.0 * (n - 1.0)) * (n - 1.0) / ((n - 2.0) * (n - 3.0)) + 3.0;
    }
    if fisher {
        k -= 3.0;
    }
    let k = F::from(k).unwrap_or_else(F::nan);

    Ok(k)
}
