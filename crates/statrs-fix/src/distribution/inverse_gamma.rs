//! The inverse gamma distribution's cdf, sf and quantile on the patched
//! incomplete gamma functions (findings 012, 024 and 025).

use super::{ContinuousCDF, internal};
use crate::function::gamma;
use statrs::distribution::InverseGammaError;
use statrs::statistics::{Max, Min};

/// The inverse gamma distribution, as `statrs::distribution::InverseGamma`
/// but with the patched `gamma_lr` and `gamma_ur` in its `cdf` and `sf` and
/// `gamma_tail_inv` in its `inverse_cdf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct InverseGamma {
    shape: f64,
    rate: f64,
}

#[rustfmt::skip]
impl InverseGamma {
    /// An inverse gamma distribution with shape `shape` and rate `rate`; an
    /// error if either is NaN, infinite or not positive.
    pub fn new(shape: f64, rate: f64) -> Result<InverseGamma, InverseGammaError> {
        if shape.is_nan() || shape.is_infinite() || shape <= 0.0 {
            return Err(InverseGammaError::ShapeInvalid);
        }

        if rate.is_nan() || rate.is_infinite() || rate <= 0.0 {
            return Err(InverseGammaError::RateInvalid);
        }

        Ok(InverseGamma { shape, rate })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for InverseGamma {
    fn cdf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            0.0
        } else if x.is_infinite() {
            1.0
        } else {
            gamma::gamma_ur(self.shape, self.rate / x)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            1.0
        } else if x.is_infinite() {
            0.0
        } else {
            gamma::gamma_lr(self.shape, self.rate / x)
        }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("p must be in [0, 1]")
        }
        if p == 0.0 {
            return self.min();
        }
        if p == 1.0 {
            return self.max();
        }
        // F(x) = Q(shape, rate / x): the smaller tail of the gamma quantile.
        let t = if p < 0.5 {
            gamma::gamma_tail_inv(self.shape, false, p)
        } else {
            gamma::gamma_tail_inv(self.shape, true, 1.0 - p)
        };
        if t >= f64::MIN_POSITIVE {
            self.rate / t
        } else {
            // A small shape, whose t can underflow where rate / t does not
            // overflow: 1 - p = t^shape / Gamma(shape + 1) (DLMF 8.7.1), with
            // ln Gamma(1 + z) = ln Gamma(2 + z) - ln(1 + z).
            let ln_gamma = gamma::ln_gamma_near_two(self.shape) - self.shape.ln_1p();
            internal::scaled_root(
                self.rate * (-ln_gamma / self.shape).exp(),
                internal::two_sum(1.0, -p),
                -self.shape,
            )
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for InverseGamma {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for InverseGamma {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
