//! The hypergeometric distribution, unchanged from statrs 0.19.1 apart from
//! the patched default `inverse_cdf` of the `DiscreteCDF` trait it
//! implements (finding 066), and its `pmf`, which is 0 above the support and
//! takes its coefficients from the patched `binomial`. Its cdf, sf and `ln_pmf`,
//! and its pmf where a coefficient overflows, are still finding 052.

use super::DiscreteCDF;
use crate::function::factorial;
use core::cmp;
use statrs::distribution::{Discrete, HypergeometricError};
use statrs::statistics::{Max, Min};

/// The hypergeometric distribution, as `statrs::distribution::Hypergeometric`.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
#[rustfmt::skip]
pub struct Hypergeometric {
    population: u64,
    successes: u64,
    draws: u64,
}

#[rustfmt::skip]
impl Hypergeometric {
    /// A hypergeometric distribution: `draws` from `population` items,
    /// `successes` of them successes; an error if `successes` or `draws`
    /// exceeds `population`.
    pub fn new(
        population: u64,
        successes: u64,
        draws: u64,
    ) -> Result<Hypergeometric, HypergeometricError> {
        if successes > population {
            return Err(HypergeometricError::TooManySuccesses);
        }

        if draws > population {
            return Err(HypergeometricError::TooManyDraws);
        }

        Ok(Hypergeometric {
            population,
            successes,
            draws,
        })
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Hypergeometric {
    fn cdf(&self, x: u64) -> f64 {
        if x < self.min() {
            0.0
        } else if x >= self.max() {
            1.0
        } else {
            let k = x;
            let ln_denom = factorial::ln_binomial(self.population, self.draws);
            (0..k + 1).fold(0.0, |acc, i| {
                acc + (factorial::ln_binomial(self.successes, i)
                    + factorial::ln_binomial(self.population - self.successes, self.draws - i)
                    - ln_denom)
                    .exp()
            })
        }
    }

    fn sf(&self, x: u64) -> f64 {
        if x < self.min() {
            1.0
        } else if x >= self.max() {
            0.0
        } else {
            let k = x;
            let ln_denom = factorial::ln_binomial(self.population, self.draws);
            (k + 1..=self.max()).fold(0.0, |acc, i| {
                acc + (factorial::ln_binomial(self.successes, i)
                    + factorial::ln_binomial(self.population - self.successes, self.draws - i)
                    - ln_denom)
                    .exp()
            })
        }
    }
}

#[rustfmt::skip]
impl Min<u64> for Hypergeometric {
    fn min(&self) -> u64 {
        (self.draws + self.successes).saturating_sub(self.population)
    }
}

#[rustfmt::skip]
impl Max<u64> for Hypergeometric {
    fn max(&self) -> u64 {
        cmp::min(self.successes, self.draws)
    }
}

#[rustfmt::skip]
impl Discrete<u64, f64> for Hypergeometric {
    fn pmf(&self, x: u64) -> f64 {
        // Above the support a coefficient is 0, but the others can overflow.
        if x > self.max() {
            0.0
        } else {
            factorial::binomial(self.successes, x)
                * factorial::binomial(self.population - self.successes, self.draws - x)
                / factorial::binomial(self.population, self.draws)
        }
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        factorial::ln_binomial(self.successes, x)
            + factorial::ln_binomial(self.population - self.successes, self.draws - x)
            - factorial::ln_binomial(self.population, self.draws)
    }
}
