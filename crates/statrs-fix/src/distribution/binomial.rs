//! The binomial distribution's cdf and sf on the patched `beta_reg`, given p
//! and 1 - p separately (findings 019 and 067).

use super::DiscreteCDF;
use crate::function::beta;
use statrs::distribution::BinomialError;
use statrs::statistics::{Max, Min};

/// The binomial distribution, as `statrs::distribution::Binomial` but with the
/// patched `beta_reg` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Binomial {
    p: f64,
    n: u64,
}

#[rustfmt::skip]
impl Binomial {
    /// A binomial distribution with success probability `p` and `n` trials; an
    /// error if `p` is NaN or outside [0, 1].
    pub fn new(p: f64, n: u64) -> Result<Binomial, BinomialError> {
        if p.is_nan() || !(0.0..=1.0).contains(&p) {
            Err(BinomialError::ProbabilityInvalid)
        } else {
            Ok(Binomial { p, n })
        }
    }

    /// The success probability.
    pub fn p(&self) -> f64 {
        self.p
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Binomial {
    fn cdf(&self, x: u64) -> f64 {
        if x >= self.n {
            1.0
        } else {
            let k = x;
            beta::beta_reg_xy((self.n - k) as f64, k as f64 + 1.0, 1.0 - self.p, self.p).0
        }
    }

    fn sf(&self, x: u64) -> f64 {
        if x >= self.n {
            0.0
        } else {
            let k = x;
            beta::beta_reg_xy(k as f64 + 1.0, (self.n - k) as f64, self.p, 1.0 - self.p).0
        }
    }
}

#[rustfmt::skip]
impl Min<u64> for Binomial {
    fn min(&self) -> u64 {
        0
    }
}

#[rustfmt::skip]
impl Max<u64> for Binomial {
    fn max(&self) -> u64 {
        self.n
    }
}
