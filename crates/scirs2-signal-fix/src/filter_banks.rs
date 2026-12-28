//! `scirs2_signal::filter_banks`'s stabilizer with the fix. `CosineModulatedFilterBank`, whose Kaiser window the
//! patch corrects too, has no copy here; a unit test in the patch checks it.

use scirs2_core::ndarray::Array1;
use scirs2_core::numeric::Complex64;
use scirs2_signal::error::SignalResult;
use scirs2_signal::filter_banks::StabilizationMethod;

use crate::filter::application::{find_polynomial_roots, polynomial_from_roots};

/// Makes filters stable.
#[rustfmt::skip]
pub struct IirStabilizer;

impl IirStabilizer {
    /// The filter `b` / `a` with its poles on or outside the unit circle moved to the radius 0.99 (`RadialProjection`
    /// and `BalancedTruncation`), or with coefficients of `a` cut to 0.95 (`ZeroPlacement`, unchanged: it doesn't
    /// always make a filter stable).
    ///
    /// `RadialProjection` is within 1e-15 of the reference on `stabilized_filter`, relative to max(|value|, scale).
    ///
    /// # Errors
    ///
    /// If a coefficient is not finite.
    #[rustfmt::skip]
    pub fn stabilize_filter(
        b: &Array1<f64>,
        a: &Array1<f64>,
        method: StabilizationMethod,
    ) -> SignalResult<(Array1<f64>, Array1<f64>)> {
        match method {
            StabilizationMethod::RadialProjection => Self::radial_projection_stabilization(b, a),
            StabilizationMethod::ZeroPlacement => Self::zero_placement_stabilization(b, a),
            StabilizationMethod::BalancedTruncation => {
                Self::balanced_truncation_stabilization(b, a)
            }
        }
    }

    /// Moves the poles.
    #[rustfmt::skip]
    fn radial_projection_stabilization(
        b: &Array1<f64>,
        a: &Array1<f64>,
    ) -> SignalResult<(Array1<f64>, Array1<f64>)> {
        // Find poles by solving characteristic polynomial
        let poles = find_polynomial_roots(&a.to_vec())?;

        // Project unstable poles inside unit circle
        let stabilized_poles: Vec<Complex64> = poles
            .iter()
            .map(|&pole| {
                if pole.norm() >= 1.0 {
                    // Project to just inside unit circle
                    pole * (0.99 / pole.norm())
                } else {
                    pole
                }
            })
            .collect();

        // Nothing to move
        if stabilized_poles == poles {
            return Ok((b.clone(), a.clone()));
        }

        // Reconstruct polynomial from stabilized poles, with the leading coefficient of `a`,
        // which the poles don't hold
        let leading = a.iter().copied().find(|&coeff| coeff != 0.0);
        let stabilized_a =
            Array1::from(polynomial_from_roots(&stabilized_poles)) * leading.unwrap_or(0.0);

        Ok((b.clone(), stabilized_a))
    }

    /// The release's second method, unchanged.
    #[rustfmt::skip]
    fn zero_placement_stabilization(
        b: &Array1<f64>,
        a: &Array1<f64>,
    ) -> SignalResult<(Array1<f64>, Array1<f64>)> {
        // Simple approach: ensure leading coefficient is positive and adjust
        let mut stabilized_a = a.clone();
        let mut stabilized_b = b.clone();

        // Normalize by leading coefficient
        if stabilized_a[0] != 0.0 {
            let leading = stabilized_a[0];
            stabilized_a /= leading;
            stabilized_b /= leading;
        }

        // Check stability by examining coefficients (simplified)
        // For a proper implementation, would need pole analysis
        for i in 1..stabilized_a.len() {
            if stabilized_a[i].abs() > 0.95 {
                stabilized_a[i] *= 0.95 / stabilized_a[i].abs();
            }
        }

        Ok((stabilized_b, stabilized_a))
    }

    /// The same as the first.
    #[rustfmt::skip]
    fn balanced_truncation_stabilization(
        b: &Array1<f64>,
        a: &Array1<f64>,
    ) -> SignalResult<(Array1<f64>, Array1<f64>)> {
        // This is a simplified version - full implementation would require
        // state-space conversion and balanced realization
        Self::radial_projection_stabilization(b, a)
    }
}
