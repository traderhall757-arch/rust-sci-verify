//! The Pareto distribution's cdf, sf, quantile and density (findings 040, 041 and 291).

use super::ContinuousCDF;
use super::internal::{ln_power_density, power_density, quotient_power, scaled_root, two_sum};
use statrs::distribution::{Continuous, ParetoError};
use statrs::statistics::{Max, Min};

/// The Pareto distribution, as `statrs::distribution::Pareto` but
/// with a `cdf` that does
/// not cancel next to the scale and powers that stay in range.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Pareto {
    scale: f64,
    shape: f64,
}

#[rustfmt::skip]
impl Pareto {
    /// A Pareto distribution with scale `scale` and shape `shape`; an error if either is
    /// NaN or not positive.
    pub fn new(scale: f64, shape: f64) -> Result<Pareto, ParetoError> {
        if scale.is_nan() || scale <= 0.0 {
            return Err(ParetoError::ScaleInvalid);
        }

        if shape.is_nan() || shape <= 0.0 {
            return Err(ParetoError::ShapeInvalid);
        }

        Ok(Pareto { scale, shape })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Pareto {
    fn cdf(&self, x: f64) -> f64 {
        if x < self.scale {
            0.0
        } else {
            // ln(x / scale), without rounding x / scale next to 1, where
            // x - scale is exact, or losing it where it is no normal number.
            let ratio = x / self.scale;
            let ln_ratio = if ratio <= 2.0 {
                ((x - self.scale) / self.scale).ln_1p()
            } else if ratio.is_finite() {
                ratio.ln()
            } else {
                x.ln() - self.scale.ln()
            };
            -(-self.shape * ln_ratio).exp_m1()
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < self.scale {
            1.0
        } else {
            let (value, rest) = quotient_power(self.scale, x, self.shape);
            value + rest
        }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("x must be in [0, 1]");
        } else {
            scaled_root(self.scale, two_sum(1.0, -p), -self.shape)
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Pareto {
    fn min(&self) -> f64 {
        self.scale
    }
}

#[rustfmt::skip]
impl Max<f64> for Pareto {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

#[rustfmt::skip]
impl Continuous<f64, f64> for Pareto {
    fn pdf(&self, x: f64) -> f64 {
        if x < self.scale {
            0.0
        } else {
            power_density(self.shape, x, (self.scale, x), false)
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if x < self.scale {
            f64::NEG_INFINITY
        } else {
            ln_power_density(self.shape, x, (self.scale, x), false)
        }
    }
}
