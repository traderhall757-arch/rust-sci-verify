//! `scirs2_interpolate`'s spline surfaces on a grid.

mod parts;

pub use parts::RectBivariateSpline;

use crate::power_of_two_at_most;
use parts::{BivariateSpline, derivative_tck, regrid, to_f64_vec};
use scirs2_core::numeric::{Float, FromPrimitive};
use std::fmt::Debug;

#[rustfmt::skip]
impl<F: Float + FromPrimitive + Debug + std::fmt::Display + crate::traits::InterpolationFloat>
    BivariateSpline<F>
{
    /// Knots and coefficients of the derivative of order `(dx, dy)`, not `(0, 0)`, the
    /// coefficients in units of the last number: a multiple of a huge one is out of range although
    /// the derivative may not be.
    #[allow(clippy::type_complexity)]
    fn derivative_parts(&self, dx: usize, dy: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, f64) {
        let (tx, ty, _) = self.parts();
        let c = self.varying.as_ref().unwrap_or(&self.c);
        let mut c = to_f64_vec(c.iter().copied());
        let unit = unit_of(&c);
        for v in &mut c {
            *v /= unit;
        }
        let (tx, ty, c) = derivative_tck(&tx, &ty, &c, self.kx, self.ky, dx, dy);
        (tx, ty, c, unit)
    }
}

/// The size, a power of two, of the largest of the finite `values` if that is above 1e150, whose
/// square is near the end of the range, and 1 otherwise.
#[rustfmt::skip]
fn unit_of(values: &[f64]) -> f64 {
    let largest = values.iter().fold(0.0, |m, v| f64::max(m, v.abs()));
    if largest > 1e150 {
        power_of_two_at_most(largest)
    } else {
        1.0
    }
}

/// [`regrid::regrid`] for values of any size, and the coefficients less a constant.
///
/// The fit is linear in z and reproduces constants.  Values that are close to the first one compared
/// with their distance from zero are fitted as the (exact) differences from it.  The squares of huge
/// values would overflow in the sum of the residuals, so these are fitted in units of their size.
#[allow(clippy::too_many_arguments)]
#[rustfmt::skip]
fn fit_in_units(
    xs: &[f64],
    ys: &[f64],
    mut z: Vec<f64>,
    bbox: [f64; 4],
    kx: usize,
    ky: usize,
    s: f64,
    maxit: usize,
) -> (regrid::RegridFit, Vec<f64>) {
    let first = z[0];
    let near = |v: &f64| (0.5..=2.0).contains(&(v / first));
    let constant = if z.iter().all(near) { first } else { 0.0 };
    let unit = unit_of(&z);
    for v in &mut z {
        *v = (*v - constant) / unit;
    }
    let mut fit = regrid::regrid(xs, ys, &z, bbox, kx, ky, s / unit / unit, maxit);
    let varying: Vec<f64> = fit.c.iter().map(|v| v * unit).collect();
    fit.c = varying.iter().map(|v| v + constant).collect();
    fit.fp = fit.fp * unit * unit;
    (fit, varying)
}
