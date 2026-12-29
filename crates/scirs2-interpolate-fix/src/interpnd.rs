//! `scirs2_interpolate`'s interpolation on grids, with the patch's way of evaluating outside the grid.

mod tensor_spline;

use scirs2_core::ndarray::{Array1, ArrayD, ArrayView2};
use scirs2_interpolate::error::InterpolateResult;
use scirs2_interpolate::interpnd as release;
use tensor_spline::{TensorSpline, pchip_fold};

pub use release::{ExtrapolateMode, InterpolationMethod};

/// scirs2-interpolate's `RegularGridInterpolator`
#[derive(Debug, Clone)]
pub struct RegularGridInterpolator {
    release: release::RegularGridInterpolator<f64>,
    points: Vec<Array1<f64>>,
    values: ArrayD<f64>,
    spline: Option<TensorSpline<f64>>,
}

/// `scipy.interpolate.RegularGridInterpolator(points, values, method)`, scirs2-interpolate's `make_interp_nd`.
///
/// # Errors
///
/// Those of scirs2-interpolate.
pub fn make_interp_nd(
    points: Vec<Array1<f64>>,
    values: ArrayD<f64>,
    method: InterpolationMethod,
    extrapolate: ExtrapolateMode,
) -> InterpolateResult<RegularGridInterpolator> {
    let release = release::make_interp_nd(points.clone(), values.clone(), method, extrapolate)?;
    let degree = match method {
        InterpolationMethod::Slinear => Some(1),
        InterpolationMethod::Cubic => Some(3),
        InterpolationMethod::Quintic => Some(5),
        _ => None,
    };
    let continued = extrapolate == ExtrapolateMode::Extrapolate;
    let spline = degree.map(|k| TensorSpline::new(&points, &values, k, continued));
    Ok(RegularGridInterpolator {
        release,
        points,
        values,
        spline: spline.transpose()?,
    })
}

impl RegularGridInterpolator {
    /// The values at the points, one in each row.
    ///
    /// # Errors
    ///
    /// Those of scirs2-interpolate.
    pub fn __call__(&self, xi: &ArrayView2<f64>) -> InterpolateResult<Array1<f64>> {
        let mut out = self.release.__call__(xi)?;
        if self.release.extrapolate_mode() != ExtrapolateMode::Extrapolate {
            return Ok(out);
        }
        let values: Vec<f64> = self.values.iter().copied().collect();
        let strides = row_major_strides(self.values.shape());
        for (row, value) in xi.rows().into_iter().zip(&mut out) {
            let query = row.to_vec();
            if let Some(spline) = &self.spline {
                *value = spline.evaluate(&query);
            } else if self.release.method() == InterpolationMethod::Pchip {
                *value = pchip_fold(&self.points, &values, &strides, &query)?;
            }
        }
        Ok(out)
    }
}

/// How far apart two neighbors along each axis are in the list of all values.
fn row_major_strides(shape: &[usize]) -> Vec<usize> {
    (1..=shape.len())
        .map(|axis| shape[axis..].iter().product())
        .collect()
}
