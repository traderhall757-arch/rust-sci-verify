//! The continuous uniform distribution's cdf, sf, quantile and density (findings 075, 076 and 301).

use super::ContinuousCDF;
use super::internal::two_sum;
use statrs::distribution::{Continuous, UniformError};
use statrs::statistics::{Max, Min};

/// The continuous uniform distribution, as `statrs::distribution::Uniform` but
/// with halves where the
/// width overflows and a quantile that does not cancel.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Uniform {
    min: f64,
    max: f64,
}

#[rustfmt::skip]
impl Uniform {
    /// A uniform distribution on `[min, max]`; an error if an end is not finite or
    /// `min < max` does not hold.
    pub fn new(min: f64, max: f64) -> Result<Uniform, UniformError> {
        if !min.is_finite() {
            return Err(UniformError::MinInvalid);
        }

        if !max.is_finite() {
            return Err(UniformError::MaxInvalid);
        }

        if min < max {
            Ok(Uniform { min, max })
        } else {
            Err(UniformError::MaxNotGreaterThanMin)
        }
    }

    /// The factor that keeps the width finite: 1, or 1/2 where `max - min`
    /// overflows.
    fn unit(&self) -> f64 {
        if (self.max - self.min).is_finite() {
            1.0
        } else {
            0.5
        }
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Uniform {
    fn cdf(&self, x: f64) -> f64 {
        if x <= self.min {
            0.0
        } else if x >= self.max {
            1.0
        } else {
            let unit = self.unit();
            (unit * x - unit * self.min) / (unit * self.max - unit * self.min)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x <= self.min {
            1.0
        } else if x >= self.max {
            0.0
        } else {
            let unit = self.unit();
            (unit * self.max - unit * x) / (unit * self.max - unit * self.min)
        }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("p must be in [0, 1], was {p}");
        } else if p == 0.0 {
            self.min
        } else if p == 1.0 {
            self.max
        } else {
            // One rounding of the sum, with the exact width.
            let unit = self.unit();
            let min = unit * self.min;
            let (width, rest) = two_sum(unit * self.max, -min);
            (width.mul_add(p, min) + rest * p) / unit
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Uniform {
    fn min(&self) -> f64 {
        self.min
    }
}

#[rustfmt::skip]
impl Max<f64> for Uniform {
    fn max(&self) -> f64 {
        self.max
    }
}

#[rustfmt::skip]
impl Continuous<f64, f64> for Uniform {
    fn pdf(&self, x: f64) -> f64 {
        if x < self.min || x > self.max {
            0.0
        } else {
            let unit = self.unit();
            unit / (unit * self.max - unit * self.min)
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if x < self.min || x > self.max {
            f64::NEG_INFINITY
        } else {
            let unit = self.unit();
            let (range, rest) = two_sum(unit * self.max, -unit * self.min);
            unit.ln() - (range.ln() + rest / range)
        }
    }
}
