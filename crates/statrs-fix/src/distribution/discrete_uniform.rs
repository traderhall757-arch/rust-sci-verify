//! The discrete uniform distribution, with its counts formed in whole numbers (finding 072), on the
//! patched default `inverse_cdf` (finding 066).

use super::DiscreteCDF;
use statrs::distribution::{Discrete, DiscreteUniformError};
use statrs::statistics::{Max, Min};

/// The whole numbers from `min` to `max`, all as probable, as
/// `statrs::distribution::DiscreteUniform`.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
#[rustfmt::skip]
pub struct DiscreteUniform {
    min: i64,
    max: i64,
}

#[rustfmt::skip]
impl DiscreteUniform {
    /// A discrete uniform distribution on `min..=max`; an error if `max < min`.
    pub fn new(min: i64, max: i64) -> Result<DiscreteUniform, DiscreteUniformError> {
        if max < min {
            Err(DiscreteUniformError::MinMaxInvalid)
        } else {
            Ok(DiscreteUniform { min, max })
        }
    }

    /// The number of values in the support, up to 2^64.
    fn size(&self) -> f64 {
        self.max.abs_diff(self.min) as f64 + 1.0
    }
}

#[rustfmt::skip]
impl DiscreteCDF<i64, f64> for DiscreteUniform {
    fn cdf(&self, x: i64) -> f64 {
        if x < self.min {
            0.0
        } else if x >= self.max {
            1.0
        } else {
            (x.abs_diff(self.min) as f64 + 1.0) / self.size()
        }
    }

    fn sf(&self, x: i64) -> f64 {
        // 1. - self.cdf(x)
        if x < self.min {
            1.0
        } else if x >= self.max {
            0.0
        } else {
            self.max.abs_diff(x) as f64 / self.size()
        }
    }
}

#[rustfmt::skip]
impl Min<i64> for DiscreteUniform {
    fn min(&self) -> i64 {
        self.min
    }
}

#[rustfmt::skip]
impl Max<i64> for DiscreteUniform {
    fn max(&self) -> i64 {
        self.max
    }
}

#[rustfmt::skip]
impl Discrete<i64, f64> for DiscreteUniform {
    fn pmf(&self, x: i64) -> f64 {
        if x >= self.min && x <= self.max {
            1.0 / self.size()
        } else {
            0.0
        }
    }

    fn ln_pmf(&self, x: i64) -> f64 {
        if x >= self.min && x <= self.max {
            -self.size().ln()
        } else {
            f64::NEG_INFINITY
        }
    }
}
