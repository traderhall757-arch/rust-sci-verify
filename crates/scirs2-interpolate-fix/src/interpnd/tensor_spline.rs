//! `scirs2_interpolate`'s tensor-product splines and PCHIP on grids.

mod fold;

pub(super) use fold::pchip_fold;

use super::row_major_strides;
use crate::bspline_modules::{basis_values, find_interval};
use crate::interp1d::pchip::{PchipExtrapolateMode, PchipInterpolator};
use scirs2_core::ndarray::{Array1, ArrayD};
use scirs2_interpolate::bspline::{ExtrapolateMode as BSplineExtrapolate, make_interp_bspline};
use scirs2_interpolate::error::{InterpolateError, InterpolateResult};
use scirs2_interpolate::traits::InterpolationFloat;

/// Tensor-product interpolating B-spline of degree `degree` on a rectilinear grid.
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub(super) struct TensorSpline<F> {
    degree: usize,
    /// Knot vector of every axis (from [`make_interp_bspline`], not-a-knot).
    knots: Vec<Array1<F>>,
    /// B-spline coefficients, row-major, same shape as the grid.
    coeffs: Vec<F>,
    /// What rounding left out of each coefficient (empty without `continued`).
    low: Vec<F>,
    strides: Vec<usize>,
}

#[rustfmt::skip]
impl<F: InterpolationFloat> TensorSpline<F> {
    /// Build the interpolant of `values` (shape = lengths of `points`, strictly increasing
    /// finite axes).  Fails with the error of the 1-D construction if an axis has fewer than
    /// `degree + 1` points or the data are not finite.  Points outside the grid are evaluated only
    /// when `continued` is set.
    pub(super) fn new(
        points: &[Array1<F>],
        values: &ArrayD<F>,
        degree: usize,
        continued: bool,
    ) -> InterpolateResult<Self> {
        let shape: Vec<usize> = points.iter().map(Array1::len).collect();
        let strides = row_major_strides(&shape);
        let mut coeffs: Vec<F> = values.iter().copied().collect();
        let total = coeffs.len();
        let mut low = vec![F::zero(); if continued { total } else { 0 }];
        let mut knots: Vec<Array1<F>> = vec![Array1::zeros(0); points.len()];

        for (axis, x) in points.iter().enumerate() {
            let n = shape[axis];
            let stride = strides[axis];
            let outer = total / (n * stride);

            // The 1-D interpolation is linear in the data: its coefficient operator K (columns =
            // coefficients of the interpolant of the unit vectors) is built with n calls of
            // `make_interp_bspline` and applied to every fibre, instead of one banded solve per
            // fibre (a 60^3 grid has 3600 fibres per axis).
            let mut operator = vec![F::zero(); n * n];
            let mut unit = Array1::<F>::zeros(n);
            for j in 0..n {
                unit[j] = F::one();
                let spline = make_interp_bspline(
                    &x.view(),
                    &unit.view(),
                    degree,
                    // only the knots and the coefficients are used
                    BSplineExtrapolate::Nan,
                )?;
                unit[j] = F::zero();
                let c = spline.coefficients();
                if c.len() != n {
                    return Err(InterpolateError::ComputationError(format!(
                        "axis {axis}: the 1-D interpolating spline has {} coefficients for \
                         {n} data points",
                        c.len()
                    )));
                }
                for i in 0..n {
                    operator[i * n + j] = c[i];
                }
                if knots[axis].is_empty() {
                    knots[axis] = spline.knot_vector().clone();
                }
            }

            // the values of the basis functions at the grid points of the axis
            let t = knots[axis].view();
            let rows: Vec<(usize, Vec<F>)> = x
                .iter()
                .map(|&xi| {
                    let span = find_interval(&t, degree, xi);
                    (span - degree, basis_values(&t, degree, span, xi))
                })
                .collect();
            let mut rest = vec![F::zero(); n];

            let mut fibre = vec![F::zero(); n];
            for o in 0..outer {
                for s in 0..stride {
                    let base = o * n * stride + s;
                    for (j, slot) in fibre.iter_mut().enumerate() {
                        *slot = coeffs[base + j * stride];
                    }
                    for i in 0..n {
                        let row = &operator[i * n..(i + 1) * n];
                        let mut acc = F::zero();
                        for (kij, &yj) in row.iter().zip(&fibre) {
                            acc += *kij * yj;
                        }
                        coeffs[base + i * stride] = acc;
                    }
                    if !continued {
                        continue;
                    }
                    // The rounded coefficients miss the data by a little: the same operator on
                    // the residuals, formed from the differences, gives what they lack.
                    for (i, (first, row)) in rows.iter().enumerate() {
                        let mut acc = low[base + i * stride];
                        for (p, &b) in row.iter().enumerate() {
                            acc += b * (fibre[i] - coeffs[base + (first + p) * stride]);
                        }
                        rest[i] = acc;
                    }
                    for i in 0..n {
                        let row = &operator[i * n..(i + 1) * n];
                        let mut acc = F::zero();
                        for (kij, &rj) in row.iter().zip(&rest) {
                            acc += *kij * rj;
                        }
                        low[base + i * stride] = acc;
                    }
                }
            }
        }
        Ok(Self {
            degree,
            knots,
            coeffs,
            low,
            strides,
        })
    }

    /// Value of the tensor spline at `x` (one coordinate per axis, finite).
    ///
    /// Outside the grid the products of basis values grow with the distance and have both signs,
    /// so that coefficients far from zero would cancel.  They add up to one, so the sum
    /// runs on the differences from the smallest coefficient instead.
    pub(super) fn evaluate(&self, x: &[F]) -> F {
        let k = self.degree;
        let d = self.knots.len();
        let mut offsets = Vec::with_capacity(d);
        let mut weights: Vec<Vec<F>> = Vec::with_capacity(d);
        for (axis, &xa) in x.iter().enumerate().take(d) {
            let t = self.knots[axis].view();
            let span = find_interval(&t, k, xa);
            weights.push(basis_values(&t, k, span, xa));
            offsets.push((span - k) * self.strides[axis]);
        }
        let outside = x.iter().zip(&self.knots).any(|(&xa, t)| {
            let (first, last) = (t[k], t[t.len() - k - 1]);
            !(first..=last).contains(&xa)
        });
        let mut total = F::zero();
        if !outside || self.low.is_empty() {
            for_each_term(&weights, &offsets, &self.strides, |offset, weight| {
                total += weight * self.coeffs[offset];
            });
            return total;
        }
        // the differences from the smallest coefficient round no more than the coefficients themselves
        let mut smallest = F::infinity();
        for_each_term(&weights, &offsets, &self.strides, |offset, _| {
            if self.coeffs[offset].abs() < smallest.abs() {
                smallest = self.coeffs[offset];
            }
        });
        for_each_term(&weights, &offsets, &self.strides, |offset, weight| {
            total += weight * ((self.coeffs[offset] - smallest) + self.low[offset]);
        });
        smallest + total
    }
}

/// Calls `term` with the offset of each coefficient of the window and the product of its weights.
#[rustfmt::skip]
fn for_each_term<F: InterpolationFloat>(
    weights: &[Vec<F>],
    offsets: &[usize],
    strides: &[usize],
    mut term: impl FnMut(usize, F),
) {
    let d = weights.len();
    let mut digits = vec![0usize; d];
    loop {
        let mut offset = 0usize;
        let mut weight = F::one();
        for axis in 0..d {
            offset += offsets[axis] + digits[axis] * strides[axis];
            weight *= weights[axis][digits[axis]];
        }
        term(offset, weight);
        // advance the odometer over (k + 1)^d terms
        let mut axis = d;
        loop {
            if axis == 0 {
                return;
            }
            axis -= 1;
            digits[axis] += 1;
            if digits[axis] < weights[axis].len() {
                break;
            }
            digits[axis] = 0;
        }
    }
}

/// The first value of the window if all of them are between half and twice as large, so that the
/// differences from it are exact, and zero otherwise.
#[rustfmt::skip]
fn window_reference<F: InterpolationFloat>(
    windows: &[(usize, usize)],
    values: &[F],
    strides: &[usize],
) -> F {
    let first: usize = windows.iter().zip(strides).map(|(w, s)| w.0 * s).sum();
    let first = values[first];
    let two = F::one() + F::one();
    let near = |v: F| {
        let ratio = v / first;
        ratio * two >= F::one() && ratio <= two
    };
    if window_all(0, 0, windows, values, strides, &near) {
        first
    } else {
        F::zero()
    }
}

/// Whether `test` holds for all nodes of the window.
#[rustfmt::skip]
fn window_all<F: InterpolationFloat>(
    axis: usize,
    base: usize,
    windows: &[(usize, usize)],
    values: &[F],
    strides: &[usize],
    test: &impl Fn(F) -> bool,
) -> bool {
    if axis == windows.len() {
        return test(values[base]);
    }
    let (lo, hi) = windows[axis];
    (lo..=hi).all(|i| {
        window_all(
            axis + 1,
            base + i * strides[axis],
            windows,
            values,
            strides,
            test,
        )
    })
}

#[allow(clippy::too_many_arguments)]
#[rustfmt::skip]
fn fold_axis<F: InterpolationFloat>(
    axis: usize,
    base: usize,
    windows: &[(usize, usize)],
    window_x: &[Array1<F>],
    values: &[F],
    reference: F,
    strides: &[usize],
    q: &[F],
) -> InterpolateResult<F> {
    if axis == windows.len() {
        return Ok(values[base] - reference);
    }
    let (lo, hi) = windows[axis];
    let mut ys = Array1::<F>::zeros(hi - lo + 1);
    for (j, idx) in (lo..=hi).enumerate() {
        ys[j] = fold_axis(
            axis + 1,
            base + idx * strides[axis],
            windows,
            window_x,
            values,
            reference,
            strides,
            q,
        )?;
    }
    let pchip = PchipInterpolator::new(&window_x[axis].view(), &ys.view(), true)?
        .with_extrapolate_mode(PchipExtrapolateMode::Polynomial);
    pchip.evaluate(q[axis])
}
