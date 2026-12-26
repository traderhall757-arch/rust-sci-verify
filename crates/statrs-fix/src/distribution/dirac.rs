//! The Dirac distribution, whose quantile is the trait's default (findings 079 and 117).

use super::ContinuousCDF;
use statrs::distribution::DiracError;
use statrs::statistics::{Max, Min};

/// The Dirac distribution, `statrs::distribution::Dirac`, with the patched default
/// `inverse_cdf`.
#[derive(Debug, Copy, Clone, PartialEq)]
#[rustfmt::skip]
pub struct Dirac(f64);

#[rustfmt::skip]
impl Dirac {
    /// All probability at `v`; an error if it is NaN.
    pub fn new(v: f64) -> Result<Self, DiracError> {
        if v.is_nan() {
            Err(DiracError::ValueInvalid)
        } else {
            Ok(Dirac(v))
        }
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Dirac {
    fn cdf(&self, x: f64) -> f64 {
        if x < self.0 { 0.0 } else { 1.0 }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < self.0 { 1.0 } else { 0.0 }
    }
}

#[rustfmt::skip]
impl Min<f64> for Dirac {
    fn min(&self) -> f64 {
        self.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Dirac {
    fn max(&self) -> f64 {
        self.0
    }
}
