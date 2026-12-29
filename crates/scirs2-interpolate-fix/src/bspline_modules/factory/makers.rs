//! Written here, not copied: the release's splines, with what rounding left out of the coefficients.

use super::super::solvers::solve_banded_least_squares_givens;
use super::super::{BSpline, ExtrapolateMode, basis_values, find_interval, release};
use super::{are_uneven, fit_residuals, interpolation_residuals};
use scirs2_core::ndarray::{Array2, ArrayView1};
use scirs2_interpolate::error::InterpolateResult;

/// `scipy.interpolate.make_interp_spline(x, y, k)`, scirs2-interpolate's `make_interp_bspline`.
///
/// # Errors
///
/// Those of scirs2-interpolate.
pub fn make_interp_bspline(
    x: &ArrayView1<f64>,
    y: &ArrayView1<f64>,
    k: usize,
    extrapolate: ExtrapolateMode,
) -> InterpolateResult<BSpline<f64>> {
    let mut spline = BSpline::from(&release::make_interp_bspline(x, y, k, extrapolate)?);
    if k <= 1 {
        return Ok(spline);
    }
    // the values of the basis functions of the columns i - k to i + k at x[i]
    let mut bands = Array2::zeros((x.len(), 2 * k + 1));
    for (i, (offset, values)) in rows(&spline.t.view(), k, x).into_iter().enumerate() {
        for (j, value) in values.into_iter().enumerate() {
            bands[[i, offset + j + k - i]] = value;
        }
    }
    let rest = interpolation_residuals(k, &bands, y, &spline.c);
    let low = release::make_interp_bspline(x, &rest.view(), k, extrapolate)?;
    spline.low = low.coefficients().clone();
    Ok(spline)
}

/// `scipy.interpolate.make_lsq_spline(x, y, t, k, w)`, scirs2-interpolate's `make_lsq_bspline`.
///
/// # Errors
///
/// Those of scirs2-interpolate.
pub fn make_lsq_bspline(
    x: &ArrayView1<f64>,
    y: &ArrayView1<f64>,
    t: &ArrayView1<f64>,
    k: usize,
    w: Option<&ArrayView1<f64>>,
    extrapolate: ExtrapolateMode,
) -> InterpolateResult<BSpline<f64>> {
    let mut spline = BSpline::from(&release::make_lsq_bspline(x, y, t, k, w, extrapolate)?);
    let weights = w.map_or_else(|| vec![1.0; x.len()], |w| w.to_vec());
    let n = spline.c.len();
    let (offsets, basis): (Vec<usize>, Vec<Vec<f64>>) = rows(t, k, x).into_iter().unzip();
    let values = Array2::from_shape_fn((x.len(), k + 1), |(i, p)| basis[i][p] * weights[i]);
    if are_uneven(&weights) {
        let rhs: Vec<f64> = y.iter().zip(&weights).map(|(y, w)| y * w).collect();
        spline.c = solve_banded_least_squares_givens(n, &offsets, &values, &rhs)?;
    }
    let rest = fit_residuals(&offsets, &values, y, &spline.c);
    spline.low = solve_banded_least_squares_givens(n, &offsets, &values, &rest)?;
    Ok(spline)
}

/// For each point the number of the first basis function that is not zero there, and the values of all k + 1.
fn rows(t: &ArrayView1<f64>, k: usize, x: &ArrayView1<f64>) -> Vec<(usize, Vec<f64>)> {
    x.iter()
        .map(|&x| {
            let span = find_interval(t, k, x);
            (span - k, basis_values(t, k, span, x))
        })
        .collect()
}
