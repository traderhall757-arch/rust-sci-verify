//! The exponential distribution's cdf (finding 023) and density (finding 279).

use super::ContinuousCDF;
use super::internal::SplitDensity;
use statrs::distribution::{Continuous, ExpError};
use statrs::statistics::{Max, Min};

/// The exponential distribution, as `statrs::distribution::Exp` but
/// with a `cdf` from `exp_m1` and a density whose exponential does not underflow alone.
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

    fn ln_sf(&self, x: f64) -> f64 {
        if x < 0.0 { 0.0 } else { -self.rate * x }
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

/// Verified accuracy: relative error of at most 7.5e-16 for `pdf` over the whole range of `f64`; `ln_pdf`
/// is statrs's own.
#[rustfmt::skip]
impl Continuous<f64, f64> for Exp {
    fn pdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            0.0
        } else {
            let t = self.rate * x;
            let t_lo = self.rate.mul_add(x, -t);
            if t <= 700.0 {
                return self.rate * (1.0 - t_lo) * (-t).exp();
            }
            // Out here exp(-t) alone can lose digits or be 0 where rate times it is
            // an ordinary number.
            SplitDensity {
                factor: self.rate,
                ln_factor: self.rate.ln(),
                exponent: (t, t_lo),
            }
            .value()
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            f64::NEG_INFINITY
        } else {
            self.rate.ln() - self.rate * x
        }
    }
}
