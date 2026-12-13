//! The log-normal distribution's cdf and sf on the patched `erfc` (finding
//! 039).

use crate::function::erf;
use core::f64::consts as f64_consts;
use statrs::distribution::{ContinuousCDF, LogNormalError};
use statrs::statistics::{Max, Min};

/// The log-normal distribution, as `statrs::distribution::LogNormal` but
/// with the patched `erfc` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct LogNormal {
    location: f64,
    scale: f64,
}

#[rustfmt::skip]
impl LogNormal {
    /// A log-normal distribution with location `location` and scale
    /// `scale`; an error if the location is NaN or the scale is not positive.
    pub fn new(location: f64, scale: f64) -> Result<LogNormal, LogNormalError> {
        if location.is_nan() {
            return Err(LogNormalError::LocationInvalid);
        }

        if scale.is_nan() || scale <= 0.0 {
            return Err(LogNormalError::ScaleInvalid);
        }

        Ok(LogNormal { location, scale })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for LogNormal {
    fn cdf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            0.0
        } else if x.is_infinite() {
            1.0
        } else {
            0.5 * erf::erfc((self.location - x.ln()) / (self.scale * f64_consts::SQRT_2))
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            1.0
        } else if x.is_infinite() {
            0.0
        } else {
            0.5 * erf::erfc((x.ln() - self.location) / (self.scale * f64_consts::SQRT_2))
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for LogNormal {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for LogNormal {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
