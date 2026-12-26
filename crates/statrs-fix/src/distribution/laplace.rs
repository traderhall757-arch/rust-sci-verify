//! The Laplace distribution's cdf, sf and quantile (findings 044 and 045).

use super::ContinuousCDF;
use super::internal::standardize;
use statrs::distribution::LaplaceError;
use statrs::statistics::{Max, Min};

/// The Laplace distribution, as `statrs::distribution::Laplace` but
/// with a standardized
/// argument that does not overflow and a quantile at 0 and 1.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Laplace {
    location: f64,
    scale: f64,
}

#[rustfmt::skip]
impl Laplace {
    /// A Laplace distribution with location `location` and scale `scale`; an error if the
    /// location is NaN or the scale is not positive.
    pub fn new(location: f64, scale: f64) -> Result<Laplace, LaplaceError> {
        if location.is_nan() {
            return Err(LaplaceError::LocationInvalid);
        }

        if scale.is_nan() || scale <= 0.0 {
            return Err(LaplaceError::ScaleInvalid);
        }

        Ok(Laplace { location, scale })
    }

    /// The probability beyond `x`, on its side of the location: at most 1/2.
    fn tail(&self, x: f64) -> f64 {
        let (z, z_lo) = standardize(x, self.location, self.scale);
        (-z.abs()).exp() * (1. - z.signum() * z_lo) / 2.
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Laplace {
    fn cdf(&self, x: f64) -> f64 {
        let y = self.tail(x);
        if x >= self.location { 1. - y } else { y }
    }

    fn sf(&self, x: f64) -> f64 {
        let y = self.tail(x);
        if x >= self.location { y } else { 1. - y }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("p must be in [0, 1]");
        };
        if p <= 0.5 {
            self.scale.mul_add((2. * p).ln(), self.location)
        } else {
            (-self.scale).mul_add((2. - 2. * p).ln(), self.location)
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Laplace {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

#[rustfmt::skip]
impl Max<f64> for Laplace {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
