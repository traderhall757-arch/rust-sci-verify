//! `scirs2_stats::corrcoef_matrix_simd` with the fix.

use crate::correlation::coefficient;
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::{Array2, ArrayBase, Data, Ix2};
use scirs2_core::numeric::{Float, FromPrimitive, NumCast};
use scirs2_core::simd_ops::SimdUnifiedOps;

/// SIMD-optimized matrix multiplication for correlation matrices
///
/// Efficiently computes correlation matrices using SIMD operations.
#[rustfmt::skip]
pub fn corrcoef_matrix_simd<F, D>(data: &ArrayBase<D, Ix2>) -> StatsResult<Array2<F>>
where
    F: Float + NumCast + SimdUnifiedOps + FromPrimitive + Clone,
    D: Data<Elem = F>,
{
    let (n_samples_, n_features) = data.dim();

    if n_samples_ < 2 {
        return Err(StatsError::invalid_argument("Need at least 2 samples"));
    }

    // NaN where a feature is constant, on the diagonal too
    let mut corr_matrix = Array2::from_elem((n_features, n_features), F::nan());
    for i in 0..n_features {
        for j in i..n_features {
            if let Ok(corr) = coefficient(&data.column(i), &data.column(j)) {
                corr_matrix[[i, j]] = corr;
                corr_matrix[[j, i]] = corr;
            }
        }
    }

    Ok(corr_matrix)
}
