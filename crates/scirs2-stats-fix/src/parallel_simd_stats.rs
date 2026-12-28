//! `scirs2_stats::corrcoef_parallel_simd` with the fix.

use crate::correlation::{coefficient, rank_coefficient};
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::{Array2, ArrayView2};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::simd_ops::SimdUnifiedOps;
use scirs2_core::{IntoParallelRefIterator, ParallelIterator};

/// Compute correlation matrix in parallel using SIMD operations
///
/// This function combines Rayon parallel processing with SIMD acceleration
/// to efficiently compute correlation matrices for large datasets.
/// Expected speedup: 2-3x over serial SIMD, 5-10x over scalar.
///
/// # Arguments
///
/// * `data` - 2D array where each column is a variable
/// * `method` - Correlation method ("pearson", "spearman")
///
/// # Returns
///
/// Correlation matrix
#[rustfmt::skip]
pub fn corrcoef_parallel_simd<F>(data: &ArrayView2<F>, method: &str) -> StatsResult<Array2<F>>
where
    F: Float + NumCast + SimdUnifiedOps + Send + Sync,
{
    if method != "pearson" && method != "spearman" {
        return Err(StatsError::invalid_argument(format!(
            "Method must be 'pearson' or 'spearman', got '{method}'"
        )));
    }

    let n_vars = data.ncols();
    let n_obs = data.nrows();

    if n_obs < 2 {
        return Err(StatsError::invalid_argument(
            "Need at least 2 observations to compute correlation",
        ));
    }

    // Create output matrix
    let mut corr_matrix = Array2::zeros((n_vars, n_vars));

    // Collect indices for upper triangle
    let mut indices = Vec::new();
    for i in 0..n_vars {
        for j in i..n_vars {
            indices.push((i, j));
        }
    }

    // Compute correlations in parallel
    let correlations: Vec<((usize, usize), F)> = indices
        .par_iter()
        .map(|&(i, j)| {
            if i == j {
                ((i, j), F::one())
            } else {
                let var_i = data.column(i);
                let var_j = data.column(j);

                // Undefined where a variable is constant
                let corr = if method == "pearson" {
                    coefficient(&var_i, &var_j)
                } else {
                    rank_coefficient(&var_i, &var_j)
                };
                let corr = corr.unwrap_or_else(|_| F::nan());

                ((i, j), corr)
            }
        })
        .collect();

    // Fill matrix
    for ((i, j), corr) in correlations {
        corr_matrix[(i, j)] = corr;
        if i != j {
            corr_matrix[(j, i)] = corr;
        }
    }

    Ok(corr_matrix)
}
