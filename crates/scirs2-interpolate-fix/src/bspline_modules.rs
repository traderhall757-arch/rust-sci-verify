//! `scirs2_interpolate`'s B-splines, with the patch's way of evaluating them outside the data. What the patch leaves
//! as it is comes from the release, or is written here in its shortest form.

mod core;
mod factory;
mod solvers;
mod twofold;

use scirs2_core::ndarray::{Array1, ArrayView1};
use scirs2_core::numeric::Float;
use scirs2_interpolate::bspline as release;
use scirs2_interpolate::error::InterpolateResult;

pub use factory::{make_interp_bspline, make_lsq_bspline};
pub use release::ExtrapolateMode;

/// scirs2-interpolate's `BSpline`
#[derive(Debug, Clone)]
pub struct BSpline<T> {
    t: Array1<T>,
    c: Array1<T>,
    k: usize,
    /// What rounding left out of the coefficients, or nothing
    low: Array1<T>,
    extrapolate: ExtrapolateMode,
}

impl BSpline<f64> {
    /// The spline with the knots `t`, the coefficients `c` and the degree `k`.
    ///
    /// # Errors
    ///
    /// Those of scirs2-interpolate.
    pub fn new(
        t: &ArrayView1<f64>,
        c: &ArrayView1<f64>,
        k: usize,
        extrapolate: ExtrapolateMode,
    ) -> InterpolateResult<Self> {
        release::BSpline::new(t, c, k, extrapolate).map(|spline| Self::from(&spline))
    }

    fn from(spline: &release::BSpline<f64>) -> Self {
        Self {
            t: spline.knot_vector().clone(),
            c: spline.coefficients().clone(),
            k: spline.degree(),
            low: Array1::zeros(0),
            extrapolate: spline.extrapolate_mode(),
        }
    }

    /// The value at `x`.
    ///
    /// # Errors
    ///
    /// Those of scirs2-interpolate: `x` is NaN, or outside the data where that is an error.
    pub fn evaluate(&self, x: f64) -> InterpolateResult<f64> {
        let (t, c) = (self.t.view(), self.c.view());
        let value = release::BSpline::new(&t, &c, self.k, self.extrapolate)?.evaluate(x)?;
        if self.extrapolate != ExtrapolateMode::Extrapolate {
            return Ok(value);
        }
        let continued = self.continued_value(find_interval(&t, self.k, x), x);
        Ok(continued.unwrap_or(value))
    }
}

impl<T: Float> BSpline<T> {
    /// The ends of the base interval.
    fn domain(&self) -> (T, T) {
        (self.t[self.k], self.t[self.t.len() - self.k - 1])
    }
}

/// The number i of the knots t\[i\] < t\[i + 1\] around `x`, the first or last ones outside.
pub(crate) fn find_interval<T: Float>(t: &ArrayView1<T>, k: usize, x: T) -> usize {
    let mut found = k;
    for i in k..t.len() - k - 1 {
        if t[i] < t[i + 1] && (t[found] == t[found + 1] || t[i] <= x) {
            found = i;
        }
    }
    found
}

/// The values of the k + 1 basis functions between the knots `span` and `span + 1` (C. de Boor, On calculating with
/// B-splines, J. Approx. Theory 6 (1972) 50-62).
pub(crate) fn basis_values<T: Float>(t: &ArrayView1<T>, k: usize, span: usize, x: T) -> Vec<T> {
    let mut values = vec![T::one()];
    for degree in 1..=k {
        let mut next = vec![T::zero(); degree + 1];
        for (j, &value) in values.iter().enumerate() {
            let (left, right) = (t[span + 1 + j - degree], t[span + 1 + j]);
            let part = value / (right - left);
            next[j] = next[j] + (right - x) * part;
            next[j + 1] = (x - left) * part;
        }
        values = next;
    }
    values
}

/// Upstream's guard notes numbers that leave the normal range; here an infinite one is enough.
struct PlainGuard {
    ok: bool,
}

impl PlainGuard {
    fn new() -> Self {
        Self { ok: true }
    }
}

/// De Boor's algorithm on the coefficients `c` from the number `first` on.
fn de_boor_window_plain<T: Float>(
    guard: &mut PlainGuard,
    t: &ArrayView1<T>,
    k: usize,
    first: usize,
    c: &mut [T],
    x: T,
) -> T {
    for r in 1..=k {
        for j in (r..=k).rev() {
            let (left, right) = (t[first + j], t[first + j + k + 1 - r]);
            let width = right - left;
            c[j] = c[j - 1] * ((right - x) / width) + c[j] * ((x - left) / width);
        }
    }
    guard.ok = c[k].is_finite();
    c[k]
}
