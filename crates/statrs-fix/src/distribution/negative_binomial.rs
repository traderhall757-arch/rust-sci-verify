//! The negative binomial distribution's cdf and sf on the patched `beta_reg`
//! (findings 019 and 070), its probabilities in Loader's form (findings 070 and 300), and a quantile that
//! reports an error where no count holds it (finding 069).

use super::internal::{self, SplitDensity};
use super::{DiscreteCDF, InverseCdfError};
use crate::function::beta;
use statrs::distribution::{Discrete, NegativeBinomialError};
use statrs::statistics::{Max, Min};

/// The number of failures before the `r`-th success, as `statrs::distribution::NegativeBinomial`
/// but with the patched `beta_reg` in its `cdf` and `sf` and its own probabilities.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct NegativeBinomial {
    r: f64,
    p: f64,
}

#[rustfmt::skip]
impl NegativeBinomial {
    /// A negative binomial distribution with `r` successes and success probability `p`; an error if `r`
    /// is NaN or negative or `p` is not in [0, 1].
    pub fn new(r: f64, p: f64) -> Result<NegativeBinomial, NegativeBinomialError> {
        if r.is_nan() || r < 0.0 {
            return Err(NegativeBinomialError::RInvalid);
        }

        if p.is_nan() || !(0.0..=1.0).contains(&p) {
            return Err(NegativeBinomialError::PInvalid);
        }

        Ok(NegativeBinomial { r, p })
    }

    /// The probability of `x > 0` failures, or `None` where it is 0 whatever `x` is.
    fn pmf_split(&self, x: u64) -> Option<SplitDensity> {
        if self.r == 0.0 || self.r == f64::INFINITY || self.p == 0.0 || self.p == 1.0 {
            return None;
        }
        let k = internal::split_count(x);
        let (n, n_err) = internal::two_sum(self.r, k.0);
        let n = (n, n_err + k.1);
        let (dev_r, _) = internal::product_deviance((self.r, 0.0), n, self.p);
        let failures = internal::sum_product(n, internal::two_sum(1.0, -self.p));
        let dev_k = internal::count_deviance(x, failures);
        let (hi, lo) = internal::two_sum(dev_r.0, dev_k.0);
        let exponent = internal::normalize(hi, lo + dev_r.1 + dev_k.1);
        Some(SplitDensity::new(
            beta::beta_power_scale(self.r, k.0),
            k.0,
            exponent,
        ))
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for NegativeBinomial {
    fn cdf(&self, x: u64) -> f64 {
        if self.r == 0.0 {
            // No failure comes before no success.
            return 1.0;
        }
        beta::beta_reg_xy_whole_b(self.r, u128::from(x) + 1, self.p, 1.0 - self.p).0
    }

    fn sf(&self, x: u64) -> f64 {
        if self.r == 0.0 {
            return 0.0;
        }
        beta::beta_reg_xy_whole_b(self.r, u128::from(x) + 1, self.p, 1.0 - self.p).1
    }

    fn try_inverse_cdf(&self, p: f64) -> Result<u64, InverseCdfError> {
        if (self.p == 1.0 || self.r == 0.0) && (0.0..=1.0).contains(&p) {
            Ok(0)
        } else {
            internal::unbounded_quantile(self, p)
        }
    }
}

#[rustfmt::skip]
impl Min<u64> for NegativeBinomial {
    fn min(&self) -> u64 {
        0
    }
}

#[rustfmt::skip]
impl Max<u64> for NegativeBinomial {
    fn max(&self) -> u64 {
        u64::MAX
    }
}

#[rustfmt::skip]
impl Discrete<u64, f64> for NegativeBinomial {
    fn pmf(&self, x: u64) -> f64 {
        if x == 0 {
            self.p.powf(self.r)
        } else {
            self.pmf_split(x).map_or(0.0, |pmf| pmf.value())
        }
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        if x > 0 {
            self.pmf_split(x).map_or(f64::NEG_INFINITY, |pmf| pmf.ln())
        } else if self.r == 0.0 || self.p == 1.0 {
            0.0
        } else {
            self.r * self.p.ln()
        }
    }
}
