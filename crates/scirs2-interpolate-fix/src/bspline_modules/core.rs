//! `scirs2_interpolate`'s B-splines outside the data.

use super::{BSpline, PlainGuard, de_boor_window_plain};
use scirs2_core::numeric::{Float, FromPrimitive, Zero};
use std::fmt::{Debug, Display};
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, RemAssign, Sub, SubAssign};

#[rustfmt::skip]
impl<T> BSpline<T>
where
    T: Float
        + FromPrimitive
        + Debug
        + Display
        + Add<Output = T>
        + Sub<Output = T>
        + Mul<Output = T>
        + Div<Output = T>
        + Zero
        + AddAssign
        + SubAssign
        + MulAssign
        + DivAssign
        + RemAssign,
{
    /// The value of the end piece at `x` outside the base interval, `None` inside it (or when a
    /// number leaves the normal range, which [`BSpline::de_boor_eval`] deals with).
    ///
    /// Outside, the weights of de Boor's algorithm grow with the distance and have both signs, so
    /// that coefficients far from zero would cancel.  The weights of all coefficients add up to
    /// one, therefore the algorithm can run on the differences from the smallest, to which
    /// the part of the coefficients that rounding left out is added.
    pub(crate) fn continued_value(&self, interval: usize, x: T) -> Option<T> {
        let (first, last) = self.domain();
        if self.k == 0 || (first..=last).contains(&x) {
            return None;
        }
        let idx = interval - self.k;
        // the differences from the smallest coefficient round no more than the coefficients themselves
        let window = (idx..=interval).map(|i| self.c[i]);
        let base = window.fold(T::infinity(), |a, b| if b.abs() < a.abs() { b } else { a });
        let mut parts: Vec<T> = (idx..=interval).map(|i| self.c[i] - base).collect();
        for (part, &low) in parts.iter_mut().zip(self.low.iter().skip(idx)) {
            *part += low;
        }
        let mut guard = PlainGuard::new();
        let t = self.t.view();
        let rest = de_boor_window_plain(&mut guard, &t, self.k, idx, &mut parts, x);
        let value = base + rest;
        (guard.ok && value.is_finite()).then_some(value)
    }
}
