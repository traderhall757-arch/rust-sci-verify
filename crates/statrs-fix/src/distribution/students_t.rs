//! Student's t distribution's cdf and sf on the patched `beta_reg` (finding 010).

use crate::function::beta;
use statrs::distribution::{ContinuousCDF, StudentsTError};
use statrs::statistics::{Max, Min};

/// Student's t distribution, as `statrs::distribution::StudentsT` but with the
/// patched `beta_reg` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct StudentsT {
    location: f64,
    scale: f64,
    freedom: f64,
}

#[rustfmt::skip]
impl StudentsT {
    /// A Student's t distribution with location `location`, scale `scale` and
    /// `freedom` degrees of freedom; an error if a parameter is NaN or the scale
    /// or the degrees of freedom are not positive.
    pub fn new(location: f64, scale: f64, freedom: f64) -> Result<StudentsT, StudentsTError> {
        if location.is_nan() {
            return Err(StudentsTError::LocationInvalid);
        }

        if scale.is_nan() || scale <= 0.0 {
            return Err(StudentsTError::ScaleInvalid);
        }

        if freedom.is_nan() || freedom <= 0.0 {
            return Err(StudentsTError::FreedomInvalid);
        }

        Ok(StudentsT {
            location,
            scale,
            freedom,
        })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for StudentsT {
    fn cdf(&self, x: f64) -> f64 {
        if self.freedom.is_infinite() {
            super::normal::cdf_unchecked(x, self.location, self.scale)
        } else {
            let k = (x - self.location) / self.scale;
            let h = self.freedom / (self.freedom + k * k);
            let ib = 0.5 * beta::beta_reg(self.freedom / 2.0, 0.5, h);
            if x <= self.location { ib } else { 1.0 - ib }
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if self.freedom.is_infinite() {
            super::normal::sf_unchecked(x, self.location, self.scale)
        } else {
            let k = (x - self.location) / self.scale;
            let h = self.freedom / (self.freedom + k * k);
            let ib = 0.5 * beta::beta_reg(self.freedom / 2.0, 0.5, h);
            if x <= self.location { 1.0 - ib } else { ib }
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for StudentsT {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

#[rustfmt::skip]
impl Max<f64> for StudentsT {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
