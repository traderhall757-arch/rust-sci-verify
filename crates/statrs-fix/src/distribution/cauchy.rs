//! The Cauchy distribution's cdf, sf, quantile and density (findings 046, 047 and 294).

use super::ContinuousCDF;
use super::internal::BOOST;
use core::f64::consts as f64_consts;
use statrs::distribution::{CauchyError, Continuous};
use statrs::statistics::{Max, Min};

/// The Cauchy distribution, as `statrs::distribution::Cauchy` but
/// with tails that do not
/// cancel, in the probabilities and in the quantile.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Cauchy {
    location: f64,
    scale: f64,
}

#[rustfmt::skip]
impl Cauchy {
    /// A Cauchy distribution with location `location` and scale `scale`; an error if the
    /// location is NaN or the scale is not positive.
    pub fn new(location: f64, scale: f64) -> Result<Cauchy, CauchyError> {
        if location.is_nan() {
            return Err(CauchyError::LocationInvalid);
        }

        if scale.is_nan() || scale <= 0.0 {
            return Err(CauchyError::ScaleInvalid);
        }

        Ok(Cauchy { location, scale })
    }

    /// The probability below `x` around `location`; with the two exchanged, that
    /// above `location` around `x`. In the lower tail from `atan(1 / z)`, as
    /// `atan(z) / pi + 1/2` would cancel.
    fn below(&self, x: f64, location: f64) -> f64 {
        // Halves, where the difference overflows.
        let unit = if (x - location).is_finite() { 1.0 } else { 0.5 };
        let distance = unit * x - unit * location;
        let scale = unit * self.scale;
        if distance < -scale {
            (scale / -distance).atan() / f64_consts::PI
        } else {
            (1.0 / f64_consts::PI) * (distance / scale).atan() + 0.5
        }
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Cauchy {
    fn cdf(&self, x: f64) -> f64 {
        self.below(x, self.location)
    }

    fn sf(&self, x: f64) -> f64 {
        self.below(self.location, x)
    }

    fn inverse_cdf(&self, x: f64) -> f64 {
        if !(0.0..=1.0).contains(&x) {
            panic!("x must be in [0, 1]");
        } else {
            // The quantile is location -+ scale cot(pi tail), with the tail exact.
            let (tail, scale) = if x < 0.5 {
                (x, -self.scale)
            } else {
                (1.0 - x, self.scale)
            };
            // One rounding, and no overflow where the sum does not.
            if tail < 1e-270 {
                // cot(pi tail) can overflow where scale times it does not.
                let cotangent = 1.0 / (f64_consts::PI * (tail * BOOST));
                (scale * BOOST).mul_add(cotangent, self.location)
            } else if tail < 0.125 {
                scale.mul_add(1.0 / (f64_consts::PI * tail).tan(), self.location)
            } else if tail < 0.375 {
                // cot(pi / 4 - y) = (1 + tan y) / (1 - tan y), exactly 1 at 1/4.
                let t = (f64_consts::PI * (0.25 - tail)).tan();
                scale.mul_add((1.0 + t) / (1.0 - t), self.location)
            } else {
                scale.mul_add((f64_consts::PI * (0.5 - tail)).tan(), self.location)
            }
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Cauchy {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

#[rustfmt::skip]
impl Max<f64> for Cauchy {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

#[rustfmt::skip]
impl Continuous<f64, f64> for Cauchy {
    fn pdf(&self, x: f64) -> f64 {
        let (z, area) = (
            (x - self.location) / self.scale,
            f64_consts::PI * self.scale,
        );
        let value = 1.0 / (area * (1.0 + z * z));
        // The infinite scale that `new` accepts leaves no density anywhere.
        if (value.is_normal() && area.is_normal()) || self.scale == f64::INFINITY {
            return value;
        }
        // A square may have left the range of f64 where the density has not.
        let (h, unit) = self.distance(x);
        unit * self.scale / h * unit / h / f64_consts::PI
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        let value = self.pdf(x);
        if value.is_normal() || self.scale == f64::INFINITY {
            value.ln()
        } else {
            let (h, unit) = self.distance(x);
            self.scale.ln() - 2.0 * (h.ln() - unit.ln()) - f64_consts::PI.ln()
        }
    }
}

#[rustfmt::skip]
impl Cauchy {
    fn distance(&self, x: f64) -> (f64, f64) {
        let unit = if (x - self.location).is_finite() {
            1.0
        } else {
            0.5
        };
        let d = unit * x - unit * self.location;
        ((unit * self.scale).hypot(d), unit)
    }
}
