//! The gamma distribution's cdf and sf on the patched `gamma_lr` and
//! `gamma_ur` (findings 012 and 032), and its density in Loader's form
//! (findings 082 and 162).

use super::internal::{self, SplitDensity};
use crate::function::gamma;
use statrs::distribution::{Continuous, ContinuousCDF, GammaError};
use statrs::statistics::{Max, Min};

/// The gamma distribution, as `statrs::distribution::Gamma` but with the
/// patched `gamma_lr` and `gamma_ur` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Gamma {
    shape: f64,
    rate: f64,
}

#[rustfmt::skip]
impl Gamma {
    /// A gamma distribution with shape `shape` and rate `rate`; an error if
    /// either is NaN or not positive, or both are infinite.
    pub fn new(shape: f64, rate: f64) -> Result<Gamma, GammaError> {
        if shape.is_nan() || shape <= 0.0 {
            return Err(GammaError::ShapeInvalid);
        }

        if rate.is_nan() || rate <= 0.0 {
            return Err(GammaError::RateInvalid);
        }

        if shape.is_infinite() && rate.is_infinite() {
            return Err(GammaError::ShapeAndRateInfinite);
        }

        Ok(Gamma { shape, rate })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Gamma {
    fn cdf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            0.0
        } else if x == self.shape && self.rate.is_infinite() {
            1.0
        } else if self.rate.is_infinite() {
            0.0
        } else if x.is_infinite() {
            1.0
        } else {
            gamma::gamma_lr(self.shape, x * self.rate)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            1.0
        } else if x == self.shape && self.rate.is_infinite() {
            0.0
        } else if self.rate.is_infinite() {
            1.0
        } else if x.is_infinite() {
            0.0
        } else {
            gamma::gamma_ur(self.shape, x * self.rate)
        }
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            panic!("default inverse_cdf implementation should be provided probability on [0,1]")
        }
        if p == 0.0 {
            return self.min();
        };
        if p == 1.0 {
            return self.max();
        };
        gamma::gamma_lr_inv(self.shape, p) / self.rate
    }
}

#[rustfmt::skip]
impl Min<f64> for Gamma {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Gamma {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

// Part 122 of the project (patch 0003); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// Verified accuracy: against mpmath, a relative error of at most 2e-13 for
/// `pdf` and 1e-13 for `ln_pdf` over the whole range of `f64` (absolute where the
/// density is within a factor of 2 of 1).
#[rustfmt::skip]
impl Continuous<f64, f64> for Gamma {
    fn pdf(&self, x: f64) -> f64 {
        if x < 0.0 || x.is_infinite() {
            0.0
        } else if self.shape.is_infinite() || self.rate.is_infinite() {
            f64::NAN
        } else if x == 0.0 {
            density_at_zero(self.shape, self.rate)
        } else {
            density_split(self.shape, self.rate, x).value()
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if x < 0.0 || x.is_infinite() {
            f64::NEG_INFINITY
        } else if self.shape.is_infinite() || self.rate.is_infinite() {
            f64::NAN
        } else if x == 0.0 {
            density_at_zero(self.shape, self.rate).ln()
        } else {
            density_split(self.shape, self.rate, x).ln()
        }
    }
}

/// The density at `x = 0`: infinite for a shape below 1, the rate for a
/// shape of 1, and 0 above.
#[rustfmt::skip]
fn density_at_zero(shape: f64, rate: f64) -> f64 {
    if shape < 1.0 {
        f64::INFINITY
    } else if shape == 1.0 {
        rate
    } else {
        0.0
    }
}

/// The density for a finite `x > 0`, with an exponent no larger than the
/// logarithm of the density needs. With `t = rate x` it is
/// `rate t^(a - 1) e^-t / Gamma(a)`.
///
/// The sum `(a - 1) ln t - t - ln Gamma(a)` rounds terms far larger than itself
/// (1.3e7 at `a = 1e6`), and the product of powers overflows. For `a > 1` the
/// density is `rate` times the Poisson probability of `k = a - 1` at the mean
/// `t`, and Loader ("Fast and Accurate Computation of Binomial Probabilities",
/// 2000) writes that as `R(k) / k exp(-D(k, t))` with
/// `R(k) = k^k e^-k / Gamma(k)` (`gamma::rgamma_scaled`) and the deviance
/// `D(k, t) = k ln(k / t) + t - k` (`internal::deviance`). The rounding error
/// of `rate x` counts there, magnified by up to `sqrt(a)`. For `a <= 1` no two
/// large terms cancel in `rate a t^(a - 1) e^-t / Gamma(1 + a)`, or, for
/// `a <= 1/2`, in the same with `t^a / x` for `rate t^(a - 1)`; `ln Gamma(1 + a)`
/// comes from its Taylor series (DLMF 5.7.3).
#[rustfmt::skip]
fn density_split(shape: f64, rate: f64, x: f64) -> SplitDensity {
    let t = rate * x;
    if t == f64::INFINITY {
        return SplitDensity {
            factor: 1.0,
            ln_factor: 0.0,
            exponent: (f64::INFINITY, 0.0),
        };
    }
    if shape > 1.0 {
        let k = internal::two_sum(shape, -1.0);
        let c = gamma::rgamma_scaled(k.0) / k.0;
        return SplitDensity {
            factor: rate * c,
            ln_factor: rate.ln() + c.ln(),
            exponent: internal::product_deviance(k, (rate, 0.0), x).0,
        };
    }
    let t_lo = rate.mul_add(x, -t);
    if shape == 1.0 {
        return SplitDensity {
            factor: rate,
            ln_factor: rate.ln(),
            exponent: (t, t_lo),
        };
    }
    let ln_t = if t < f64::MIN_POSITIVE {
        rate.ln() + x.ln()
    } else {
        t.ln()
    };
    // The density is c t^-w e^-t / Gamma(1 + a), and 1 - a is exact above 1/2.
    let (factor, ln_factor, w, ln_gamma_1p) = if shape <= 0.5 {
        let ln_gamma_1p = gamma::ln_gamma_near_two(shape) - shape.ln_1p();
        (shape / x, shape.ln() - x.ln(), -shape, ln_gamma_1p)
    } else {
        let ln_gamma_1p = gamma::ln_gamma_near_two(shape - 1.0);
        let ln_factor = rate.ln() + shape.ln();
        (rate * shape, ln_factor, 1.0 - shape, ln_gamma_1p)
    };
    let power = w * ln_t;
    let (hi, lo) = internal::two_sum(power, t);
    let lo = lo + w.mul_add(ln_t, -power) + t_lo + ln_gamma_1p;
    SplitDensity {
        factor,
        ln_factor,
        exponent: internal::normalize(hi, lo),
    }
}
