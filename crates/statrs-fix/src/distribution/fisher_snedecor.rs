//! The F distribution's cdf and sf on the patched `beta_reg` (finding 021).

use crate::function::beta;
use statrs::distribution::{ContinuousCDF, FisherSnedecorError};
use statrs::statistics::{Max, Min};

/// The F distribution, as `statrs::distribution::FisherSnedecor` but with the
/// patched `beta_reg` in its `cdf` and `sf`.
#[derive(Debug, Copy, Clone, PartialEq)]
#[rustfmt::skip]
pub struct FisherSnedecor {
    freedom_1: f64,
    freedom_2: f64,
}

#[rustfmt::skip]
impl FisherSnedecor {
    /// An F distribution with `freedom_1` and `freedom_2` degrees of freedom; an
    /// error if either is NaN, infinite or not positive.
    pub fn new(freedom_1: f64, freedom_2: f64) -> Result<FisherSnedecor, FisherSnedecorError> {
        if !freedom_1.is_finite() || freedom_1 <= 0.0 {
            return Err(FisherSnedecorError::Freedom1Invalid);
        }

        if !freedom_2.is_finite() || freedom_2 <= 0.0 {
            return Err(FisherSnedecorError::Freedom2Invalid);
        }

        Ok(FisherSnedecor {
            freedom_1,
            freedom_2,
        })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for FisherSnedecor {
    fn cdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            0.0
        } else if x.is_infinite() {
            1.0
        } else {
            beta::beta_reg(
                self.freedom_1 / 2.0,
                self.freedom_2 / 2.0,
                self.freedom_1 * x / (self.freedom_1 * x + self.freedom_2),
            )
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < 0.0 {
            1.0
        } else if x.is_infinite() {
            0.0
        } else {
            beta::beta_reg(
                self.freedom_2 / 2.0,
                self.freedom_1 / 2.0,
                1. - ((self.freedom_1 * x) / (self.freedom_1 * x + self.freedom_2)),
            )
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for FisherSnedecor {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for FisherSnedecor {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
