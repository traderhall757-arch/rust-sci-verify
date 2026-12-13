//! The Bernoulli distribution, statrs 0.19.1's on the patched `Binomial` and
//! the patched default `inverse_cdf` of the `DiscreteCDF` trait (finding
//! 066).

use super::{Binomial, DiscreteCDF};
use statrs::distribution::BinomialError;
use statrs::distribution::Discrete;
use statrs::statistics::{Max, Min};

/// The Bernoulli distribution, as `statrs::distribution::Bernoulli` but on
/// the patched `Binomial`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Bernoulli {
    b: Binomial,
}

#[rustfmt::skip]
impl Bernoulli {
    /// The Bernoulli distribution with success probability `p`; an error if
    /// `p` is NaN or outside [0, 1].
    pub fn new(p: f64) -> Result<Bernoulli, BinomialError> {
        Binomial::new(p, 1).map(|b| Bernoulli { b })
    }
}

/// `pmf` and `ln_pmf` through the patched `Binomial` (finding 067).
#[rustfmt::skip]
impl Discrete<u64, f64> for Bernoulli {
    fn pmf(&self, x: u64) -> f64 {
        self.b.pmf(x)
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        self.b.ln_pmf(x)
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Bernoulli {
    fn cdf(&self, x: u64) -> f64 {
        if x >= 1 { 1. } else { 1. - self.b.p() }
    }

    fn sf(&self, x: u64) -> f64 {
        self.b.sf(x)
    }
}

#[rustfmt::skip]
impl Min<u64> for Bernoulli {
    fn min(&self) -> u64 {
        0
    }
}

#[rustfmt::skip]
impl Max<u64> for Bernoulli {
    fn max(&self) -> u64 {
        1
    }
}
