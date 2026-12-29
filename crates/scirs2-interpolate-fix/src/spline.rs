//! `scirs2_interpolate`'s `interp1d`.

use crate::bspline_modules::{ExtrapolateMode, make_interp_bspline};
use scirs2_core::ndarray::{Array1, ArrayView1};
use scirs2_interpolate::error::InterpolateResult;
use scirs2_interpolate::spline::{Interp1dFill, interp1d_scipy_with as release};

/// `scipy.interpolate.interp1d(x, y, kind, fill_value="extrapolate")(xq)`: the values of
/// `interp1d_scipy_with`, whose kinds "slinear", "quadratic" and "cubic" are B-splines.
///
/// # Errors
///
/// Those of scirs2-interpolate.
pub fn interp1d_scipy_with(
    x: &ArrayView1<f64>,
    y: &ArrayView1<f64>,
    kind: &str,
    xq: &ArrayView1<f64>,
) -> InterpolateResult<Array1<f64>> {
    let k = match kind {
        "slinear" => 1,
        "quadratic" => 2,
        "cubic" => 3,
        _ => return release(x, y, kind, None, Interp1dFill::Extrapolate, false)?(xq),
    };
    let mut order: Vec<usize> = (0..x.len()).collect();
    order.sort_by(|&i, &j| x[i].total_cmp(&x[j]));
    let [x, y] = [x, y].map(|v| order.iter().map(|&i| v[i]).collect::<Array1<f64>>());
    let spline = make_interp_bspline(&x.view(), &y.view(), k, ExtrapolateMode::Extrapolate)?;
    xq.iter().map(|&x| spline.evaluate(x)).collect()
}
