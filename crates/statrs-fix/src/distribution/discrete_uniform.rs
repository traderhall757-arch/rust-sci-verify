//! The discrete uniform distribution, unchanged from statrs 0.19.1 apart
//! from the patched default `inverse_cdf` of the `DiscreteCDF` trait it
//! implements (finding 066; its cdf is still finding 072).

use super::DiscreteCDF;
use statrs::distribution::DiscreteUniformError;
use statrs::statistics::{Max, Min};

/// The discrete uniform distribution, as
/// `statrs::distribution::DiscreteUniform`.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
#[rustfmt::skip]
pub struct DiscreteUniform {
    min: i64,
    max: i64,
}

#[rustfmt::skip]
impl DiscreteUniform {
    /// The discrete uniform distribution on `min..=max`; an error if
    /// `max < min`.
    pub fn new(min: i64, max: i64) -> Result<DiscreteUniform, DiscreteUniformError> {
        if max < min {
            Err(DiscreteUniformError::MinMaxInvalid)
        } else {
            Ok(DiscreteUniform { min, max })
        }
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
            let lower = self.min as f64;
            let upper = self.max as f64;
            let ans = (x as f64 - lower + 1.0) / (upper - lower + 1.0);
            if ans > 1.0 { 1.0 } else { ans }
        }
    }

    fn sf(&self, x: i64) -> f64 {
        // 1. - self.cdf(x)
        if x < self.min {
            1.0
        } else if x >= self.max {
            0.0
        } else {
            let lower = self.min as f64;
            let upper = self.max as f64;
            let ans = (upper - x as f64) / (upper - lower + 1.0);
            if ans > 1.0 { 1.0 } else { ans }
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
