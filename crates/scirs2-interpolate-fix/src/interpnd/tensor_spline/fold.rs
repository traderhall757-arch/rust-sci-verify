//! Written here, not copied: the start of upstream's `pchip_fold`.

use super::{fold_axis, window_reference};
use scirs2_core::ndarray::Array1;
use scirs2_interpolate::error::InterpolateResult;

/// PCHIP along one axis after the other, on the nodes next to the cell of the point `q`: two on each side.
pub(crate) fn pchip_fold(
    points: &[Array1<f64>],
    values: &[f64],
    strides: &[usize],
    q: &[f64],
) -> InterpolateResult<f64> {
    let window = |(axis, &x): (&Array1<f64>, &f64)| {
        let before = axis.iter().filter(|&&v| v <= x).count();
        let cell = before.clamp(1, axis.len() - 1) - 1;
        (cell.saturating_sub(1), (cell + 2).min(axis.len() - 1))
    };
    let windows: Vec<(usize, usize)> = points.iter().zip(q).map(window).collect();
    let nodes = |(axis, &(first, last)): (&Array1<f64>, &(usize, usize))| {
        (first..=last).map(|i| axis[i]).collect()
    };
    let window_x: Vec<Array1<f64>> = points.iter().zip(&windows).map(nodes).collect();
    let inside = |(axis, x): (&Array1<f64>, &f64)| (axis[0]..=axis[axis.len() - 1]).contains(x);
    let reference = if points.iter().zip(q).all(inside) {
        0.0
    } else {
        window_reference(&windows, values, strides)
    };
    let value = fold_axis(0, 0, &windows, &window_x, values, reference, strides, q)?;
    Ok(reference + value)
}
