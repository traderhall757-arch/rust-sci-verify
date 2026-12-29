//! What `scirs2_interpolate`'s two ways to make a B-spline add to the coefficients.

mod makers;

pub use makers::{make_interp_bspline, make_lsq_bspline};

use scirs2_core::ndarray::{Array1, Array2, ArrayView1};
use scirs2_core::numeric::Float;

/// What the coefficients `c` leave of the ordinates `y`, for the banded matrix of
/// [`make_interp_bspline`].  Its rows add up to one, so each residual is formed from the differences
/// between the ordinate and the coefficients, which are small where the spline is.
#[rustfmt::skip]
fn interpolation_residuals<T: Float>(
    k: usize,
    bands: &Array2<T>,
    y: &ArrayView1<T>,
    c: &Array1<T>,
) -> Array1<T> {
    let residual = |i: usize| {
        let columns = i.saturating_sub(k)..(i + k + 1).min(y.len());
        let terms = columns.map(|j| bands[[i, j + k - i]] * (y[i] - c[j]));
        terms.fold(T::zero(), |sum, v| sum + v)
    };
    (0..y.len()).map(residual).collect()
}

/// Whether the largest weight is more than ten times the smallest one that is not zero.
#[rustfmt::skip]
fn are_uneven<T: Float>(weights: &[T]) -> bool {
    let used = || weights.iter().map(|v| v.abs()).filter(|v| *v > T::zero());
    let smallest = used().fold(T::infinity(), T::min);
    weights
        .iter()
        .any(|v| v.abs() / T::from(10.0).unwrap_or_else(T::one) > smallest)
}

/// What the coefficients `c` leave of the ordinates `y`, for the rows (offset and values) of the
/// weighted matrix of [`make_lsq_bspline`]; see [`interpolation_residuals`].
#[rustfmt::skip]
fn fit_residuals<T: Float>(
    offsets: &[usize],
    values: &Array2<T>,
    y: &ArrayView1<T>,
    c: &Array1<T>,
) -> Vec<T> {
    let residual = |(i, offset): (usize, &usize)| {
        let terms = values.row(i).into_iter().zip(c.iter().skip(*offset));
        terms.fold(T::zero(), |sum, (&v, &cj)| sum + v * (y[i] - cj))
    };
    offsets.iter().enumerate().map(residual).collect()
}
