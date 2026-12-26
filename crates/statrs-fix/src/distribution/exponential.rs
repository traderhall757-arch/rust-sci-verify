//! The exponential distribution's cdf (finding 023).

use super::ContinuousCDF;
use statrs::distribution::ExpError;
use statrs::statistics::{Max, Min};

/// The exponential distribution, as `statrs::distribution::Exp` but
/// with a `cdf` from `exp_m1`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Exp {
    rate: f64,
}

#[rustfmt::skip]
impl Exp {
    /// An exponential distribution with rate `rate`; an error if it is NaN or not positive.
    pub fn new(rate: f64) -> Result<Exp, ExpError> {
        if rate.is_nan() || rate <= 0.0 {
            Err(ExpError::RateInvalid)
        } else {
            Ok(Exp { rate })
        }
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Exp {
    fn cdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            0.0
        } else {
            -(-self.rate * x).exp_m1()
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < 0.0 { 1.0 } else { (-self.rate * x).exp() }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        -(-p).ln_1p() / self.rate
    }
}

#[rustfmt::skip]
impl Min<f64> for Exp {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Exp {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
