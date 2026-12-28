//! `scirs2_stats::iqr_simd` with the fix.

use crate::error::{StatsError, StatsResult};
use crate::quantile_simd::{Interpolation, quartile_range, quickselect_simd};
use scirs2_core::ndarray::{ArrayBase, DataMut, Ix1};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::simd_ops::SimdUnifiedOps;

/// SIMD-optimized Interquartile Range (IQR)
///
/// Computes the interquartile range with optional outlier detection
/// using SIMD-accelerated quantile computation.
///
/// # Arguments
///
/// * `x` - Input array (will be modified)
/// * `rng` - Range multiplier for outlier bounds (typically 1.5)
/// * `interpolation` - Interpolation method for quantile computation
/// * `keep_dims` - Whether to keep dimensions in output
///
/// # Returns
///
/// The interquartile range
#[rustfmt::skip]
pub fn iqr_simd<F, D>(
    x: &mut ArrayBase<D, Ix1>,
    _rng: F,
    interpolation: &str,
    _keep_dims: bool,
) -> StatsResult<F>
where
    F: Float + NumCast + SimdUnifiedOps + std::fmt::Display,
    D: DataMut<Elem = F>,
{
    if x.is_empty() {
        return Err(StatsError::invalid_argument(
            "Cannot compute IQR of empty array",
        ));
    }

    let method = Interpolation::named(interpolation)?;
    // A value that is no number has no place in the order.
    if x.iter().any(|v| v.is_nan()) {
        return Ok(F::nan());
    }
    let n = x.len();
    let data = x.as_slice_mut().expect("Operation failed");
    Ok(quartile_range(n, method, |i| quickselect_simd(data, i)))
}
