//! The Levy distribution's cdf, sf, quantile and density (findings 048, 049 and 295).

use super::ContinuousCDF;
use super::internal::{SplitDensity, standardize, two_sum};
use crate::function::erf::{erf, erfc};
use core::f64::consts as f64_consts;
use statrs::distribution::{Continuous, LevyError};
use statrs::function::erf::erfc_inv;
use statrs::statistics::{Max, Min};

/// The Levy distribution, as `statrs::distribution::Levy` but
/// with the patched `erfc` at an
/// argument whose rounding errors are put back.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Levy {
    mu: f64,
    c: f64,
}

#[rustfmt::skip]
impl Levy {
    /// A Levy distribution with location `mu` and scale `c`; an error if either is NaN or
    /// infinite or the scale is not positive.
    pub fn new(mu: f64, c: f64) -> Result<Levy, LevyError> {
        if mu.is_nan() || mu.is_infinite() {
            return Err(LevyError::LocationInvalid);
        }
        if c.is_nan() || c.is_infinite() || c <= 0.0 {
            return Err(LevyError::ScaleInvalid);
        }
        Ok(Levy { mu, c })
    }

    /// `sqrt(c / (2 (x - mu)))` for a finite `x > mu`, and what its rounding
    /// errors take from it, relative to it.
    fn erfc_argument(&self, x: f64) -> (f64, f64) {
        let (z, z_lo) = standardize(x, self.mu, self.c);
        if z > 1e200 {
            // 1 / (2 z) can underflow where its root does not.
            let half = 0.5 * x - 0.5 * self.mu;
            return (0.5 * (self.c.sqrt() / half.sqrt()), 0.0);
        }
        let u = 0.5 / z;
        let s = u.sqrt();
        // c / (2 (x - mu)) = u + u_lo, and its root is s + (u - s^2 + u_lo) / (2 s).
        let u_lo = ((-u).mul_add(z, 0.5) - u * z_lo) / z;
        let rest = ((-s).mul_add(s, u) + u_lo) / (2.0 * u);
        (s, if rest.is_finite() { rest } else { 0.0 })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Levy {
    fn cdf(&self, x: f64) -> f64 {
        if x <= self.mu {
            0.0
        } else if x > 0.0 && x.is_infinite() {
            1.0
        } else {
            let (s, rest) = self.erfc_argument(x);
            // erfc(s (1 + rest)): its condition number in s is s times
            // 2 e^(-s^2) / (sqrt(pi) erfc(s)), about s + sqrt(s^2 + 3/2).
            erfc(s) * (1.0 - s * (s + (s * s + 1.5).sqrt()) * rest)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x <= self.mu {
            1.0
        } else if x > 0.0 && x.is_infinite() {
            0.0
        } else {
            erf(self.erfc_argument(x).0)
        }
    }

    fn inverse_cdf(&self, x: f64) -> f64 {
        if !(0.0..=1.0).contains(&x) {
            panic!("x must be in [0, 1]");
        } else {
            let y = erfc_inv(x);
            // One rounding, and no overflow where the sum does not.
            self.c.mul_add(0.5 / (y * y), self.mu)
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Levy {
    fn min(&self) -> f64 {
        self.mu
    }
}

#[rustfmt::skip]
impl Max<f64> for Levy {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

#[rustfmt::skip]
impl Continuous<f64, f64> for Levy {
    fn pdf(&self, x: f64) -> f64 {
        if x <= self.mu || x == f64::INFINITY {
            0.0
        } else {
            self.density_split(x).value()
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if x <= self.mu || x == f64::INFINITY {
            f64::NEG_INFINITY
        } else {
            self.density_split(x).ln_of_value()
        }
    }
}

#[rustfmt::skip]
impl Levy {
    fn density_split(&self, x: f64) -> SplitDensity {
        let unit = if (x - self.mu).is_finite() { 1.0 } else { 0.5 };
        let (d, d_err) = two_sum(unit * x, -unit * self.mu);
        let (u, u_lo) = standardize(0.5 * unit * self.c, 0.0, d);
        let rest = u_lo - u * (d_err / d);
        let root = (unit * self.c / f64_consts::TAU).sqrt() / d.sqrt();
        SplitDensity::new(
            unit * root,
            d,
            (u, if rest.is_finite() { rest } else { 0.0 }),
        )
    }
}
