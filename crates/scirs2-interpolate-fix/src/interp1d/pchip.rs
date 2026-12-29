//! `scirs2_interpolate`'s PCHIP curves.

mod parts;

pub use parts::{PchipExtrapolateMode, PchipInterpolator};

use parts::{Form, Point, find_segment, in_range, reject_nan, tangent_value};
use scirs2_core::numeric::{Float, FromPrimitive};
use scirs2_interpolate::error::{InterpolateError, InterpolateResult};
use std::fmt::Debug;

#[rustfmt::skip]
impl<F: Float + FromPrimitive + Debug> PchipInterpolator<F> {
    /// Evaluate the interpolation at the given point
    ///
    /// # Arguments
    ///
    /// * `xnew` - The x coordinate at which to evaluate the interpolation
    ///
    /// # Returns
    ///
    /// The interpolated y value at `xnew`
    ///
    /// # Errors
    ///
    /// Returns an error if `xnew` is outside the interpolation range and
    /// extrapolation is disabled, [`InterpolateError::InvalidInput`] if `xnew` is NaN, and
    /// [`InterpolateError::Overflow`] if the (extrapolated) value exceeds the floating-point
    /// range.
    pub fn evaluate(&self, xnew: F) -> InterpolateResult<F> {
        let n = self.x.len();

        // Check if we're extrapolating (a NaN fails both comparisons and is rejected)
        let inside = xnew >= self.x[0] && xnew <= self.x[n - 1];
        let is_extrapolating = !inside;
        if is_extrapolating {
            reject_nan(xnew, "query point")?;
        }
        if is_extrapolating && !self.extrapolate {
            return Err(InterpolateError::OutOfBounds(
                "xnew is outside the interpolation range".to_string(),
            ));
        }

        // Handle linear extrapolation mode: the tangent at the end knot
        if is_extrapolating && self.extrapolate_mode == PchipExtrapolateMode::Linear {
            let right = xnew > self.x[n - 1];
            let end = if right { n - 1 } else { 0 };
            return in_range(
                tangent_value(self.y[end], self.pieces.end_slope(right), self.x[end], xnew),
                "PCHIP extrapolated value",
            );
        }

        // Special case: xnew is exactly the last point (non-extrapolating)
        if !is_extrapolating && xnew == self.x[n - 1] {
            return Ok(self.y[n - 1]);
        }

        // Find the segment index (binary search; the end segments serve extrapolation)
        let idx = find_segment(&self.x, xnew);

        // For polynomial extrapolation the Hermite parameter `u` lies outside [0, 1].  There the
        // basis functions h00 and h01 are about 2 u^3 and -2 u^3, and ordinates far from zero
        // would cancel in their sum; the power form starts from the difference of the ordinates.
        let form = if is_extrapolating {
            Form::Power
        } else {
            Form::Basis
        };
        in_range(
            self.pieces.value(form, &self.segment(idx), Point::At(xnew)),
            "PCHIP value",
        )
    }
}
