//! The beta distribution's cdf and sf on the patched `beta_reg`, `sf` from
//! its upper tail directly (finding 019), and its quantile on the patched
//! `inv_beta_reg` (finding 020).

use crate::function::beta;
use statrs::distribution::{BetaError, ContinuousCDF, InverseCdfError};
use statrs::statistics::{Max, Min};

/// The beta distribution, as `statrs::distribution::Beta` but with the patched
/// `beta_reg` in its `cdf` and `sf` and the patched `inv_beta_reg` in its
/// `inverse_cdf` and `try_inverse_cdf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Beta {
    shape_a: f64,
    shape_b: f64,
}

#[rustfmt::skip]
impl Beta {
    /// A beta distribution with shapes `shape_a` and `shape_b`; an error if either
    /// is NaN or not positive, or both are infinite.
    pub fn new(shape_a: f64, shape_b: f64) -> Result<Beta, BetaError> {
        if shape_a.is_nan() || shape_a.is_infinite() || shape_a <= 0.0 {
            return Err(BetaError::ShapeAInvalid);
        }

        if shape_b.is_nan() || shape_b.is_infinite() || shape_b <= 0.0 {
            return Err(BetaError::ShapeBInvalid);
        }

        Ok(Beta { shape_a, shape_b })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Beta {
    fn cdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            0.0
        } else if x >= 1.0 {
            1.0
        } else if self.shape_a == 1.0 && self.shape_b == 1.0 {
            x
        } else {
            beta::beta_reg(self.shape_a, self.shape_b, x)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < 0.0 {
            1.0
        } else if x >= 1.0 {
            0.0
        } else if self.shape_a == 1.0 && self.shape_b == 1.0 {
            1. - x
        } else {
            // The complement from the same evaluation: `1 - beta_reg(a, b, x)`
            // loses the digits of a small upper tail, and
            // `beta_reg(b, a, 1 - x)` loses the lower tail when `1.0 - x`
            // rounds to 1.0 for tiny x (< ~1.1e-16). See #432
            beta::beta_reg_xy(self.shape_a, self.shape_b, x, 1.0 - x).1
        }
    }

    fn inverse_cdf(&self, x: f64) -> f64 {
        if !(0.0..=1.0).contains(&x) {
            panic!("x must be in [0, 1]");
        } else {
            beta::inv_beta_reg(self.shape_a, self.shape_b, x)
        }
    }

    fn try_inverse_cdf(&self, x: f64) -> Result<f64, InverseCdfError> {
        if !(0.0..=1.0).contains(&x) {
            Err(InverseCdfError::ArgumentOutOfRange)
        } else {
            Ok(beta::inv_beta_reg(self.shape_a, self.shape_b, x))
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Beta {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Beta {
    fn max(&self) -> f64 {
        1.0
    }
}
