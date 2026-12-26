//! The F distribution's cdf and sf on the patched `beta_reg`, with both of
//! its arguments unrounded (finding 021), and its quantile from the patched
//! `inv_beta_reg_odds` without cancellation (finding 022), and its density in
//! Loader's form (finding 282).

use super::internal::{self, SplitDensity};
use crate::function::beta;
use statrs::distribution::{Continuous, ContinuousCDF, FisherSnedecorError};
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

/// The density at a finite `x > 0`. With `a = d1 / 2`, `b = d2 / 2` and
/// `z = d1 x / (d1 x + d2)` it is `z^a (1 - z)^b / (B(a, b) x)`, a binomial
/// probability up to its factor, which Loader ("Fast and Accurate Computation of
/// Binomial Probabilities", 2000) writes with no large terms that cancel:
///
/// `R(a) R(b) / R(n) exp(-D(a, n z) - D(b, n (1 - z))) / x`, `n = a + b`,
///
/// with `R(s) = s^s e^-s / Gamma(s)` (`beta::beta_power_scale`) and the deviance
/// `D` of `internal::deviance`. The powers of the definition overflow from about
/// 140 degrees of freedom on. The deviances magnify the errors of the means `n z` and
/// `n (1 - z)` and of their distances from `a` and `b`,
/// `n z - a = a b (x - 1) / (a x + b)`, so all are formed in two doubles. For
/// `x > 1` numerator and denominator are divided by `x`, so that `a x` does not
/// overflow. NaN where `a + b` overflows.
#[rustfmt::skip]
fn density_split(d1: f64, d2: f64, x: f64) -> SplitDensity {
    let (a, b) = (0.5 * d1, 0.5 * d2);
    let above = internal::two_sum(x, -1.0);
    // z : 1 - z = p : q.
    let (p, q) = if x <= 1.0 {
        (internal::two_product(a, x), (b, 0.0))
    } else {
        ((a, 0.0), internal::quotient(b, x))
    };
    let (sum, sum_lo) = internal::two_sum(p.0, q.0);
    let sum = (sum, sum_lo + p.1 + q.1);
    let (z, y) = (
        internal::sum_quotient(p, sum),
        internal::sum_quotient(q, sum),
    );
    let gap = if x <= 1.0 {
        internal::sum_product(internal::sum_product(y, (a, 0.0)), above)
    } else {
        let share = internal::sum_quotient(above, (x, 0.0));
        internal::sum_product(internal::sum_product(z, (b, 0.0)), share)
    };
    let n = internal::two_sum(a, b);
    let deviance = |shape: f64, mean: (f64, f64), gap: (f64, f64), ln_x: f64| {
        if mean.0.is_normal() {
            internal::deviance(shape, mean, gap)
        } else {
            // shape / mean from logarithms, as the mean has lost its digits.
            (shape * ((sum.0 / n.0).ln() + ln_x - 1.0), 0.0)
        }
    };
    let ln_x = x.ln();
    let dev_a = deviance(a, internal::sum_product(z, n), gap, -ln_x.min(0.0));
    let dev_b = deviance(
        b,
        internal::sum_product(y, n),
        (-gap.0, -gap.1),
        ln_x.max(0.0),
    );
    let (hi, lo) = internal::two_sum(dev_a.0, dev_b.0);
    let c = beta::beta_power_scale(a.min(b), a.max(b));
    SplitDensity::new(c, x, internal::normalize(hi, lo + dev_a.1 + dev_b.1))
}

/// Verified accuracy: relative error of at most 2.3e-13 for `pdf`, and 1.3e-14 for `ln_pdf` (absolute
/// where the density is close to 1), for 1e-200 to 1e15 degrees of freedom.
#[rustfmt::skip]
impl Continuous<f64, f64> for FisherSnedecor {
    fn pdf(&self, x: f64) -> f64 {
        if x.is_infinite() || x < 0.0 {
            0.0
        } else if x == 0.0 {
            density_at_zero(self.freedom_1)
        } else {
            density_split(self.freedom_1, self.freedom_2, x).value()
        }
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        if x.is_infinite() || x < 0.0 {
            f64::NEG_INFINITY
        } else if x == 0.0 {
            density_at_zero(self.freedom_1).ln()
        } else {
            density_split(self.freedom_1, self.freedom_2, x).ln_of_value()
        }
    }
}

/// The density at 0, its limit from the right: next to 0 it is `x^(d1 / 2 - 1)`
/// times a factor that is 1 for `d1 = 2`.
#[rustfmt::skip]
fn density_at_zero(d1: f64) -> f64 {
    if d1 < 2.0 {
        f64::INFINITY
    } else if d1 == 2.0 {
        1.0
    } else {
        0.0
    }
}
