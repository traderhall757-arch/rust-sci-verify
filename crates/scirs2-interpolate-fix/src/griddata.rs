//! `scirs2_interpolate`'s `griddata` with its method `Nearest`.

use crate::scattered_nd::make_nearest_neighbor_interpolator;
use scirs2_core::ndarray::{Array1, ArrayView1, ArrayView2};

/// `scipy.interpolate.griddata(points, values, xi, method="nearest")`
#[must_use]
pub fn griddata(
    points: &ArrayView2<f64>,
    values: &ArrayView1<f64>,
    xi: &ArrayView2<f64>,
) -> Array1<f64> {
    make_nearest_neighbor_interpolator(points, values).evaluate(xi)
}
