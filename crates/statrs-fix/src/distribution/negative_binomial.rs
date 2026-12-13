//! The negative binomial distribution's cdf and sf on the patched `beta_reg`,
//! given p, 1 - p and the exact k + 1 (findings 019 and 070).

use super::DiscreteCDF;
use crate::function::beta;
use statrs::distribution::NegativeBinomialError;
use statrs::statistics::{Max, Min};

/// The negative binomial distribution, as
/// `statrs::distribution::NegativeBinomial` but with the patched `beta_reg` in
/// its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct NegativeBinomial {
    r: f64,
    p: f64,
}

#[rustfmt::skip]
impl NegativeBinomial {
    /// A negative binomial distribution with `r` successes and success
    /// probability `p`; an error if `r` is NaN or negative, or `p` is NaN or
    /// outside [0, 1].
    pub fn new(r: f64, p: f64) -> Result<NegativeBinomial, NegativeBinomialError> {
        if r.is_nan() || r < 0.0 {
            return Err(NegativeBinomialError::RInvalid);
        }

        if p.is_nan() || !(0.0..=1.0).contains(&p) {
            return Err(NegativeBinomialError::PInvalid);
        }

        Ok(NegativeBinomial { r, p })
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for NegativeBinomial {
    fn cdf(&self, x: u64) -> f64 {
        beta::beta_reg_xy_whole_b(self.r, u128::from(x) + 1, self.p, 1.0 - self.p).0
    }

    fn sf(&self, x: u64) -> f64 {
        beta::beta_reg_xy_whole_b(self.r, u128::from(x) + 1, self.p, 1.0 - self.p).1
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
