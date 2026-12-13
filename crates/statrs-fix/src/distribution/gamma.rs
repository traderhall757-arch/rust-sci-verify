//! The gamma distribution's cdf and sf on the patched `gamma_lr` and
//! `gamma_ur` (findings 012 and 032).

use crate::function::gamma;
use statrs::distribution::{ContinuousCDF, GammaError};
use statrs::statistics::{Max, Min};

/// The gamma distribution, as `statrs::distribution::Gamma` but with the
/// patched `gamma_lr` and `gamma_ur` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Gamma {
    shape: f64,
    rate: f64,
}

#[rustfmt::skip]
impl Gamma {
    /// A gamma distribution with shape `shape` and rate `rate`; an error if
    /// either is NaN or not positive, or both are infinite.
    pub fn new(shape: f64, rate: f64) -> Result<Gamma, GammaError> {
        if shape.is_nan() || shape <= 0.0 {
            return Err(GammaError::ShapeInvalid);
        }

        if rate.is_nan() || rate <= 0.0 {
            return Err(GammaError::RateInvalid);
        }

        if shape.is_infinite() && rate.is_infinite() {
            return Err(GammaError::ShapeAndRateInfinite);
        }

        Ok(Gamma { shape, rate })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Gamma {
    fn cdf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            0.0
        } else if x == self.shape && self.rate.is_infinite() {
            1.0
        } else if self.rate.is_infinite() {
            0.0
        } else if x.is_infinite() {
            1.0
        } else {
            gamma::gamma_lr(self.shape, x * self.rate)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            1.0
        } else if x == self.shape && self.rate.is_infinite() {
            0.0
        } else if self.rate.is_infinite() {
            1.0
        } else if x.is_infinite() {
            0.0
        } else {
            gamma::gamma_ur(self.shape, x * self.rate)
        }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("default inverse_cdf implementation should be provided probability on [0,1]")
        }
        if p == 0.0 {
            return self.min();
        };
        if p == 1.0 {
            return self.max();
        };
        gamma::gamma_lr_inv(self.shape, p) / self.rate
    }
}

#[rustfmt::skip]
impl Min<f64> for Gamma {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Gamma {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
