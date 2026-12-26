//! The chi distribution's cdf, sf and quantile on the patched incomplete gamma
//! functions (findings 012, 035 and 036), and its density in Loader's form (finding 281).

use super::ContinuousCDF;
use super::internal::{self, SplitDensity};
use crate::function::gamma;
use core::f64::consts as f64_consts;
use core::num::NonZeroU64;
use statrs::distribution::{ChiError, Continuous};
use statrs::statistics::{Max, Min};

/// The chi distribution, as `statrs::distribution::Chi` but with the patched
/// `gamma_lr` and `gamma_ur` in its `cdf` and `sf` and `gamma_lr_inv` in its
/// `inverse_cdf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Chi {
    freedom: NonZeroU64,
}

#[rustfmt::skip]
impl Chi {
    /// A chi distribution with `freedom` degrees of freedom; an error if it is 0.
    pub fn new(freedom: u64) -> Result<Chi, ChiError> {
        match NonZeroU64::new(freedom) {
            Some(freedom) => Ok(Self { freedom }),
            None => Err(ChiError::FreedomInvalid),
        }
    }

    /// The degrees of freedom.
    pub fn freedom(&self) -> u64 {
        self.freedom.get()
    }
}

/// `sqrt(2 / pi)`, the density of the chi distribution with one degree of
/// freedom at 0.
#[rustfmt::skip]
const SQRT_2_DIV_PI: f64 = 0.7978845608028654;

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Chi {
    fn cdf(&self, x: f64) -> f64 {
        if x == f64::INFINITY {
            1.0
        } else if x <= 0.0 {
            0.0
        } else if self.freedom() == 1 && x < 1e-100 {
            // The first term of the series, where x^2 can underflow.
            x * SQRT_2_DIV_PI
        } else {
            gamma::gamma_lr(self.freedom() as f64 / 2.0, x * x / 2.0)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x == f64::INFINITY {
            0.0
        } else if x <= 0.0 {
            1.0
        } else {
            gamma::gamma_ur(self.freedom() as f64 / 2.0, x * x / 2.0)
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
        if self.freedom() == 1 && p < 1e-100 {
            // F(x) = x sqrt(2 / pi), where x^2 can underflow.
            return p / SQRT_2_DIV_PI;
        }
        // F(x) = P(k / 2, x^2 / 2).
        (2.0 * gamma::gamma_lr_inv(self.freedom() as f64 / 2.0, p)).sqrt()
    }
}

#[rustfmt::skip]
impl Min<f64> for Chi {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Chi {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

#[rustfmt::skip]
impl Chi {
    /// The density at a finite `x > 0`, `2 t^(k/2) e^-t / (Gamma(k/2) x)` with
    /// `t = x^2 / 2`, whose rounding error counts, magnified by up to `sqrt(k)`.
    fn density_split(&self, x: f64) -> SplitDensity {
        let half = 0.5 * x;
        let t = half * x;
        let t = (t, half.mul_add(x, -t));
        if self.freedom.get() == 1 {
            return SplitDensity::new(SQRT_2_DIV_PI, 1.0, t);
        }
        let ln_t = 2.0 * x.ln() - f64_consts::LN_2;
        internal::gamma_power_split(0.5 * self.freedom() as f64, t, ln_t, (2.0, x))
    }

    /// Whether the density is 0 at `x`: outside the support, and at its end 0
    /// for more than one degree of freedom.
    fn is_density_zero(&self, x: f64) -> bool {
        x < 0.0 || x == f64::INFINITY || (x == 0.0 && self.freedom.get() > 1)
    }
}

/// Verified accuracy: relative error of at most 1.4e-13 for `pdf`, and 3.5e-14 for `ln_pdf` (absolute
/// where the density is close to 1), for up to 1e15 degrees of freedom.
#[rustfmt::skip]
impl Continuous<f64, f64> for Chi {
    fn pdf(&self, x: f64) -> f64 {
        if self.is_density_zero(x) {
            0.0
        } else {
            self.density_split(x).value()
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if self.is_density_zero(x) {
            f64::NEG_INFINITY
        } else {
            self.density_split(x).ln()
        }
    }
}
