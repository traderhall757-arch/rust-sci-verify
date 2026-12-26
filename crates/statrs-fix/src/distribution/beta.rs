//! The beta distribution's cdf and sf on the patched `beta_reg` (finding 019), its quantile on the patched
//! `inv_beta_reg` (020), and its density in Loader's form (164).

use super::internal::{self, SplitDensity};
use crate::function::beta;
use statrs::distribution::{BetaError, Continuous, ContinuousCDF, InverseCdfError};
use statrs::statistics::{Max, Min};

/// The beta distribution, as `statrs::distribution::Beta` but with the patched
/// `beta_reg` in its `cdf` and `sf` and the patched `inv_beta_reg` in its
/// `inverse_cdf` and `try_inverse_cdf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Beta {
    shape_a: f64,
    shape_b: f64,
}

#[rustfmt::skip]
impl Beta {
    /// A beta distribution with shapes `shape_a` and `shape_b`; an error if either
    /// is NaN or not positive, or both are infinite.
    pub fn new(shape_a: f64, shape_b: f64) -> Result<Beta, BetaError> {
        if shape_a.is_nan() || shape_a.is_infinite() || shape_a <= 0.0 {
            return Err(BetaError::ShapeAInvalid);
        }

        if shape_b.is_nan() || shape_b.is_infinite() || shape_b <= 0.0 {
            return Err(BetaError::ShapeBInvalid);
        }

        Ok(Beta { shape_a, shape_b })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Beta {
    fn cdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            0.0
        } else if x >= 1.0 {
            1.0
        } else if self.shape_a == 1.0 && self.shape_b == 1.0 {
            x
        } else {
            beta::beta_reg(self.shape_a, self.shape_b, x)
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < 0.0 {
            1.0
        } else if x >= 1.0 {
            0.0
        } else if self.shape_a == 1.0 && self.shape_b == 1.0 {
            1. - x
        } else {
            // The complement from the same evaluation: `1 - beta_reg(a, b, x)`
            // loses the digits of a small upper tail, and
            // `beta_reg(b, a, 1 - x)` loses the lower tail when `1.0 - x`
            // rounds to 1.0 for tiny x (< ~1.1e-16). See #432
            beta::beta_reg_xy(self.shape_a, self.shape_b, x, 1.0 - x).1
        }
    }

    fn inverse_cdf(&self, x: f64) -> f64 {
        if !(0.0..=1.0).contains(&x) {
            panic!("x must be in [0, 1]");
        } else {
            beta::inv_beta_reg(self.shape_a, self.shape_b, x)
        }
    }

    fn try_inverse_cdf(&self, x: f64) -> Result<f64, InverseCdfError> {
        if !(0.0..=1.0).contains(&x) {
            Err(InverseCdfError::ArgumentOutOfRange)
        } else {
            Ok(beta::inv_beta_reg(self.shape_a, self.shape_b, x))
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for Beta {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for Beta {
    fn max(&self) -> f64 {
        1.0
    }
}

// Part 122 of the project (patch 0003); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// Verified accuracy: against mpmath, for shapes up to 1e30, a relative error of
/// at most 2e-13 for `pdf` and 1e-13 for `ln_pdf` (absolute where the density is
/// within a factor of 2 of 1).
#[rustfmt::skip]
impl Continuous<f64, f64> for Beta {
    fn pdf(&self, x: f64) -> f64 {
        if !(0.0..=1.0).contains(&x) {
            0.0
        } else if self.shape_a == 1.0 && self.shape_b == 1.0 {
            1.0
        } else if x == 0.0 {
            density_at_end(self.shape_a, self.shape_b)
        } else if x == 1.0 {
            density_at_end(self.shape_b, self.shape_a)
        } else {
            density_split(self.shape_a, self.shape_b, x).value()
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if !(0.0..=1.0).contains(&x) {
            f64::NEG_INFINITY
        } else if self.shape_a == 1.0 && self.shape_b == 1.0 {
            0.0
        } else if x == 0.0 {
            density_at_end(self.shape_a, self.shape_b).ln()
        } else if x == 1.0 {
            density_at_end(self.shape_b, self.shape_a).ln()
        } else {
            density_split(self.shape_a, self.shape_b, x).ln()
        }
    }
}

/// The density at the end of the support that belongs to the shape `near`:
/// infinite for `near < 1`, the other shape for `near = 1`, and 0 above.
#[rustfmt::skip]
fn density_at_end(near: f64, far: f64) -> f64 {
    if near < 1.0 {
        f64::INFINITY
    } else if near == 1.0 {
        far
    } else {
        0.0
    }
}

/// The density at `0 < x < 1`.
///
/// For both shapes above 1 the density is `n + 1` times the binomial
/// probability of `k = a - 1` successes in `n = a + b - 2` trials, which Loader
/// ("Fast and Accurate Computation of Binomial Probabilities", 2000) writes with
/// the deviances `D` of `internal::deviance`, with no large terms that cancel:
///
/// `(n + 1) n / (k m) R(k) R(m) / R(n) exp(-D(k, n x) - D(m, n (1 - x)))`
///
/// with `m = b - 1` and `R(z) = z^z e^-z / Gamma(z)`
/// (`beta::beta_power_scale`). `n x` and `n (1 - x)` are formed with their
/// rounding errors. With a shape of at most 1 the terms of
/// `(1 - a) ln x + (1 - b) ln(1 - x)` and `B(a, b)` itself are moderate, and are
/// used as they are.
#[rustfmt::skip]
fn density_split(a: f64, b: f64, x: f64) -> SplitDensity {
    let (k, m) = (internal::two_sum(a, -1.0), internal::two_sum(b, -1.0));
    if a <= 1.0 || b <= 1.0 {
        let (ln_x, ln_y) = (x.ln(), (-x).ln_1p());
        let (p, q) = (k.0 * ln_x, m.0 * ln_y);
        let p_lo = k.0.mul_add(ln_x, -p) + k.1 * ln_x;
        let q_lo = m.0.mul_add(ln_y, -q) + m.1 * ln_y;
        let (hi, lo) = internal::two_sum(-p, -q);
        // B can overflow, or underflow to a number with few digits.
        let (factor, ln_factor) = match beta::beta(a, b) {
            scale if scale.is_normal() => (1.0 / scale, -scale.ln()),
            _ => (0.0, -beta::ln_beta(a, b)),
        };
        return SplitDensity {
            factor,
            ln_factor,
            exponent: internal::normalize(hi, lo - p_lo - q_lo),
        };
    }
    // The exponent is stationary in n at n = k + m, so the low parts of k and m
    // (at most 1, and 0 for shapes up to 2^53) need not enter n.
    let n = internal::two_sum(k.0, m.0);
    let (dev_k, nx) = internal::product_deviance(k, n, x);
    let (ny, ny_err) = internal::two_sum(n.0, -nx.0);
    let ny = internal::two_sum(ny, ny_err + n.1 - nx.1);
    let dev_m = internal::real_deviance(m, ny);
    let (hi, lo) = internal::two_sum(dev_k.0, dev_m.0);
    let (small, large) = (k.0.min(m.0), k.0.max(m.0));
    let c = beta::beta_power_scale(small, large) / small * (n.0 / large) * (n.0 + 1.0);
    SplitDensity {
        factor: c,
        ln_factor: c.ln(),
        exponent: internal::normalize(hi, lo + dev_k.1 + dev_m.1),
    }
}
