//! The inverse gamma distribution's cdf and sf on the patched `gamma_lr`
//! and `gamma_ur` (findings 012 and 024).

use crate::function::gamma;
use statrs::distribution::{ContinuousCDF, InverseGammaError};
use statrs::statistics::{Max, Min};

/// The inverse gamma distribution, as `statrs::distribution::InverseGamma`
/// but with the patched `gamma_lr` and `gamma_ur` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct InverseGamma {
    shape: f64,
    rate: f64,
}

#[rustfmt::skip]
impl InverseGamma {
    /// An inverse gamma distribution with shape `shape` and rate `rate`; an
    /// error if either is NaN, infinite or not positive.
    pub fn new(shape: f64, rate: f64) -> Result<InverseGamma, InverseGammaError> {
        if shape.is_nan() || shape.is_infinite() || shape <= 0.0 {
            return Err(InverseGammaError::ShapeInvalid);
        }

        if rate.is_nan() || rate.is_infinite() || rate <= 0.0 {
            return Err(InverseGammaError::RateInvalid);
        }

        Ok(InverseGamma { shape, rate })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for InverseGamma {
    fn cdf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            0.0
        } else if x.is_infinite() {
            1.0
        } else {
            gamma::gamma_ur(self.shape, self.rate / x)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            1.0
        } else if x.is_infinite() {
            0.0
        } else {
            gamma::gamma_lr(self.shape, self.rate / x)
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for InverseGamma {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for InverseGamma {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
