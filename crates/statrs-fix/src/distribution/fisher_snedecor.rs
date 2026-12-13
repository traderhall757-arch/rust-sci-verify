//! The F distribution's cdf and sf on the patched `beta_reg`, with both of
//! its arguments unrounded (finding 021), and its quantile from the patched
//! `inv_beta_reg_odds` without cancellation (finding 022).

use crate::function::beta;
use statrs::distribution::{ContinuousCDF, FisherSnedecorError};
use statrs::statistics::{Max, Min};

/// The F distribution, as `statrs::distribution::FisherSnedecor` but with the
/// patched `beta_reg` in its `cdf` and `sf` and the patched quantile.
#[derive(Debug, Copy, Clone, PartialEq)]
#[rustfmt::skip]
pub struct FisherSnedecor {
    freedom_1: f64,
    freedom_2: f64,
}

#[rustfmt::skip]
impl FisherSnedecor {
    /// An F distribution with `freedom_1` and `freedom_2` degrees of freedom; an
    /// error if either is NaN, infinite or not positive.
    pub fn new(freedom_1: f64, freedom_2: f64) -> Result<FisherSnedecor, FisherSnedecorError> {
        if !freedom_1.is_finite() || freedom_1 <= 0.0 {
            return Err(FisherSnedecorError::Freedom1Invalid);
        }

        if !freedom_2.is_finite() || freedom_2 <= 0.0 {
            return Err(FisherSnedecorError::Freedom2Invalid);
        }

        Ok(FisherSnedecor {
            freedom_1,
            freedom_2,
        })
    }
}

/// The cdf and sf of the F distribution with `d1` and `d2` degrees of
/// freedom at finite `x >= 0`: `I_z(d1 / 2, d2 / 2)` and its complement,
/// with `z = d1 x / (d1 x + d2)` and `1 - z = d2 / (d1 x + d2)` both passed
/// to the incomplete beta function, so neither is formed as 1 minus the
/// other (which loses the digits of a small sf for large `x`). Where `z`
/// or `1 - z` is so small that it can underflow, `beta::beta_reg_small_x`
/// takes its square root as a ratio of square roots.
#[rustfmt::skip]
fn cdf_sf_pair(d1: f64, d2: f64, x: f64) -> (f64, f64) {
    let (a, b) = (d1 / 2.0, d2 / 2.0);
    let (root_1, root_2) = (d1.sqrt() * x.sqrt(), d2.sqrt());
    if let Some(i) = beta::beta_reg_small_x(a, b, root_1, root_2) {
        return (i, 1.0 - i);
    }
    if let Some(j) = beta::beta_reg_small_x(b, a, root_2, root_1) {
        return (1.0 - j, j);
    }
    let v = d1 * x;
    let sum = v + d2;
    let (z, y) = if sum.is_finite() {
        (v / sum, d2 / sum)
    } else {
        let q = (root_2 / root_1) * (root_2 / root_1);
        (1.0 / (1.0 + q), q / (1.0 + q))
    };
    beta::beta_reg_xy(a, b, z, y)
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for FisherSnedecor {
    fn cdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            0.0
        } else if x.is_infinite() {
            1.0
        } else {
            cdf_sf_pair(self.freedom_1, self.freedom_2, x).0
        }
    }

    fn sf(&self, x: f64) -> f64 {
        if x < 0.0 {
            1.0
        } else if x.is_infinite() {
            0.0
        } else {
            cdf_sf_pair(self.freedom_1, self.freedom_2, x).1
        }
    }

    fn inverse_cdf(&self, x: f64) -> f64 {
        if !(0.0..=1.0).contains(&x) {
            panic!("x must be in [0, 1]");
        } else {
            // z / (1 - z) from the root and its complement, both to full
            // relative accuracy (no `1 / z - 1`), or from its logarithm where
            // the ratio underflows or overflows.
            let (z, y, s) = beta::inv_beta_reg_odds(self.freedom_1 / 2.0, self.freedom_2 / 2.0, x);
            let ratio = z / y;
            if ratio.is_normal() {
                self.freedom_2 / self.freedom_1 * ratio
            } else {
                (s + self.freedom_2.ln() - self.freedom_1.ln()).exp()
            }
        }
    }
}

#[rustfmt::skip]
impl Min<f64> for FisherSnedecor {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for FisherSnedecor {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}
