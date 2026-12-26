//! The Weibull distribution's cdf, sf and quantile (findings 037 and 038).

use super::ContinuousCDF;
use super::internal::{quotient_power, scaled_root};
use statrs::distribution::WeibullError;
use statrs::statistics::{Max, Min};

/// The Weibull distribution, as `statrs::distribution::Weibull` but
/// with a `cdf`, `sf` and
/// `inverse_cdf` whose powers stay in range.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Weibull {
    shape: f64,
    scale: f64,
    scale_pow_shape_inv: f64,
}

#[rustfmt::skip]
impl Weibull {
    /// A Weibull distribution with shape `shape` and scale `scale`; an error if either is
    /// NaN or not positive.
    pub fn new(shape: f64, scale: f64) -> Result<Weibull, WeibullError> {
        if shape.is_nan() || shape <= 0.0 {
            return Err(WeibullError::ShapeInvalid);
        }

        if scale.is_nan() || scale <= 0.0 {
            return Err(WeibullError::ScaleInvalid);
        }

        Ok(Weibull {
            shape,
            scale,
            scale_pow_shape_inv: scale.powf(-shape),
        })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Weibull {
    fn cdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            0.0
        } else {
            let (t, t_lo) = quotient_power(x, self.scale, self.shape);
            -(-(t + t_lo)).exp_m1()
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < 0.0 {
            1.0
        } else {
            let (t, t_lo) = quotient_power(x, self.scale, self.shape);
            (-t).exp() * (1.0 - t_lo)
        }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("x must be in [0, 1]");
        }

        scaled_root(self.scale, (-(-p).ln_1p(), 0.0), self.shape)
    }
}

#[rustfmt::skip]
impl Min<f64> for Weibull {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Weibull {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
