//! The chi distribution's cdf and sf on the patched `gamma_lr` and
//! `gamma_ur` (findings 012 and 035).

use crate::function::gamma;
use core::num::NonZeroU64;
use statrs::distribution::{ChiError, ContinuousCDF};
use statrs::statistics::{Max, Min};

/// The chi distribution, as `statrs::distribution::Chi` but with the patched
/// `gamma_lr` and `gamma_ur` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Chi {
    freedom: NonZeroU64,
}

#[rustfmt::skip]
impl Chi {
    /// A chi distribution with `freedom` degrees of freedom; an error if it is 0.
    pub fn new(freedom: u64) -> Result<Chi, ChiError> {
        match NonZeroU64::new(freedom) {
            Some(freedom) => Ok(Self { freedom }),
            None => Err(ChiError::FreedomInvalid),
        }
    }

    /// The degrees of freedom.
    pub fn freedom(&self) -> u64 {
        self.freedom.get()
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Chi {
    fn cdf(&self, x: f64) -> f64 {
        if x == f64::INFINITY {
            1.0
        } else if x <= 0.0 {
            0.0
        } else {
            gamma::gamma_lr(self.freedom() as f64 / 2.0, x * x / 2.0)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x == f64::INFINITY {
            0.0
        } else if x <= 0.0 {
            1.0
        } else {
            gamma::gamma_ur(self.freedom() as f64 / 2.0, x * x / 2.0)
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Chi {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Chi {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
