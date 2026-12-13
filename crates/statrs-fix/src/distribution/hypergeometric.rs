//! The hypergeometric distribution, unchanged from statrs 0.19.1 apart from
//! the patched default `inverse_cdf` of the `DiscreteCDF` trait it
//! implements (finding 066; its cdf and sf are still finding 052).

use super::DiscreteCDF;
use core::cmp;
use statrs::distribution::HypergeometricError;
use statrs::function::factorial;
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
