//! `scirs2_stats::spearman_r_simd`, `partial_correlation_simd`, `simd_pearson_correlation_matrix` and
//! `simd_spearman_correlation_batch` with the fix.

use crate::correlation::{coefficient, partial_coefficient, rank_coefficient};
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::{Array1, Array2, ArrayBase, ArrayView1, ArrayView2, Data, Ix1};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::simd_ops::SimdUnifiedOps;

/// Compute Spearman rank correlation using SIMD operations
///
/// This function computes the Spearman rank correlation coefficient using
/// SIMD acceleration after converting values to ranks.
///
/// # Arguments
///
/// * `x` - First input array
/// * `y` - Second input array
///
/// # Returns
///
/// Spearman's rank correlation coefficient
#[rustfmt::skip]
pub fn spearman_r_simd<F, D>(x: &ArrayBase<D, Ix1>, y: &ArrayBase<D, Ix1>) -> StatsResult<F>
where
    F: Float + NumCast + SimdUnifiedOps,
    D: Data<Elem = F>,
{
    if x.len() != y.len() {
        return Err(StatsError::dimension_mismatch(
            "Arrays must have the same length",
        ));
    }

    if x.is_empty() {
        return Err(StatsError::invalid_argument("Arrays cannot be empty"));
    }

    rank_coefficient(x, y)
}

/// Compute partial correlation using SIMD operations
///
/// Computes the partial correlation between x and y, controlling for z.
///
/// # Arguments
///
/// * `x` - First variable
/// * `y` - Second variable
/// * `z` - Controlling variables (can be multivariate)
///
/// # Returns
///
/// Partial correlation coefficient
#[rustfmt::skip]
pub fn partial_correlation_simd<F>(
    x: &ArrayView1<F>,
    y: &ArrayView1<F>,
    z: &ArrayView2<F>,
) -> StatsResult<F>
where
    F: Float + NumCast + SimdUnifiedOps,
{
    if x.len() != y.len() || x.len() != z.nrows() {
        return Err(StatsError::dimension_mismatch(
            "All arrays must have compatible dimensions",
        ));
    }

    partial_coefficient(x, y, z)
}

/// Compute the full Pearson correlation matrix for a dataset using SIMD
/// dot-product kernels and Rayon parallelism across variable pairs.
///
/// The data layout follows the convention where **rows are observations** and
/// **columns are variables** (i.e. each column is one variable).
///
/// # Algorithm
///
/// 1. For every off-diagonal `(i, j)` pair compute the Pearson r.
/// 2. Assemble the symmetric result matrix.
///
/// # Arguments
///
/// * `data` — 2-D array with shape `(n_obs, n_vars)`.
///
/// # Errors
///
/// Returns [`StatsError`] when fewer than 2 observations are present, the
/// data contains fewer than 2 variables, or a column has zero variance.
#[rustfmt::skip]
pub fn simd_pearson_correlation_matrix(data: &ArrayView2<f64>) -> StatsResult<Array2<f64>> {
    let n_obs = data.nrows();
    let n_vars = data.ncols();

    if n_obs < 2 {
        return Err(StatsError::invalid_argument(
            "At least 2 observations are required for Pearson correlation",
        ));
    }
    if n_vars < 2 {
        return Err(StatsError::invalid_argument(
            "At least 2 variables are required for a correlation matrix",
        ));
    }

    use scirs2_core::parallel_ops::*;

    // ── Step 1: build upper-triangle pair list ────────────────────────────────
    let pairs: Vec<(usize, usize)> = (0..n_vars)
        .flat_map(|i| ((i + 1)..n_vars).map(move |j| (i, j)))
        .collect();

    // ── Step 2: parallel computation of each (i, j) correlation ──────────────
    let corrs: Result<Vec<((usize, usize), f64)>, StatsError> = pairs
        .par_iter()
        .map(|&(i, j)| Ok(((i, j), coefficient(&data.column(i), &data.column(j))?)))
        .collect();

    let corrs = corrs?;

    // ── Step 3: assemble the symmetric matrix ─────────────────────────────────
    let mut out = Array2::<f64>::zeros((n_vars, n_vars));
    for j in 0..n_vars {
        out[(j, j)] = 1.0;
    }
    for ((i, j), r) in corrs {
        out[(i, j)] = r;
        out[(j, i)] = r;
    }

    Ok(out)
}

/// Compute the Spearman rank correlation of a single reference vector `x`
/// against every column in `ys` using SIMD-accelerated rank-based Pearson
/// computation and Rayon parallelism.
///
/// # Arguments
///
/// * `x`  — Reference vector of length `n`.
/// * `ys` — 2-D array with shape `(n, m)`.  Each column is one comparison
///           target.
///
/// # Returns
///
/// A length-`m` array where element `k` is `spearman_r(x, ys.column(k))`.
///
/// # Errors
///
/// Returns [`StatsError`] when `x` is empty, the row count of `ys` doesn't
/// match `x.len()`, or any column has zero variance in rank space.
#[rustfmt::skip]
pub fn simd_spearman_correlation_batch(
    x: &ArrayView1<f64>,
    ys: &ArrayView2<f64>,
) -> StatsResult<Array1<f64>> {
    let n = x.len();
    if n == 0 {
        return Err(StatsError::invalid_argument(
            "Reference vector x must not be empty",
        ));
    }
    if ys.nrows() != n {
        return Err(StatsError::dimension_mismatch(
            "Number of rows in ys must equal the length of x",
        ));
    }
    let m = ys.ncols();
    if m == 0 {
        return Err(StatsError::invalid_argument(
            "ys must have at least one column",
        ));
    }

    use scirs2_core::parallel_ops::*;

    let results: Result<Vec<f64>, StatsError> = (0..m)
        .into_par_iter()
        .map(|j| rank_coefficient(x, &ys.column(j)))
        .collect();

    let results = results?;
    Ok(Array1::from_vec(results))
}
