//! The Poisson distribution's cdf and sf on the patched `gamma_lr` and
//! `gamma_ur` (finding 012).

use super::DiscreteCDF;
use crate::function::gamma;
use statrs::distribution::PoissonError;
use statrs::statistics::{Max, Min};

/// The Poisson distribution, as `statrs::distribution::Poisson` but with the
/// patched `gamma_lr` and `gamma_ur` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Poisson {
    lambda: f64,
}

#[rustfmt::skip]
impl Poisson {
    /// A Poisson distribution with mean `lambda`; an error if it is NaN or not
    /// positive.
    pub fn new(lambda: f64) -> Result<Poisson, PoissonError> {
        if lambda.is_nan() || lambda <= 0.0 {
            Err(PoissonError::LambdaInvalid)
        } else {
            Ok(Poisson { lambda })
        }
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Poisson {
    fn cdf(&self, x: u64) -> f64 {
        gamma::gamma_ur(x as f64 + 1.0, self.lambda)
    }

    fn sf(&self, x: u64) -> f64 {
        gamma::gamma_lr(x as f64 + 1.0, self.lambda)
    }
}

#[rustfmt::skip]
impl Min<u64> for Poisson {
    fn min(&self) -> u64 {
        0
    }
}

#[rustfmt::skip]
impl Max<u64> for Poisson {
    fn max(&self) -> u64 {
        u64::MAX
    }
}
