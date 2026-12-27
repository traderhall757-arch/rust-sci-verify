//! The hypergeometric distribution (findings 052, 071 and 298): probabilities from Stirling's
//! formula and deviances, and a cdf and sf that add up the quotients of neighbouring
//! probabilities away from the mode.

use super::DiscreteCDF;
use super::internal::{self, SplitDensity};
use crate::function::factorial;
use core::cmp;
use statrs::distribution::{Discrete, HypergeometricError};
use statrs::statistics::{Max, Min, Mode};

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

    /// The most probable value, `floor((n + 1) (K + 1) / (N + 2))`.
    pub(crate) fn peak(&self) -> u64 {
        let product = (u128::from(self.draws) + 1).saturating_mul(u128::from(self.successes) + 1);
        // At most min(n, K), so it fits.
        (product / (u128::from(self.population) + 2)) as u64
    }

    /// The counts for `x` in the support.
    fn table(&self, x: u64) -> Table {
        Table {
            hits: x,
            left: self.successes - x,
            misses: self.draws - x,
            rest: self.population - self.successes - (self.draws - x),
        }
    }
}

/// The four counts that a value `x` stands for: successes and failures, drawn and left.
#[derive(Copy, Clone)]
#[rustfmt::skip]
struct Table {
    /// Successes drawn, `x`.
    hits: u64,
    /// Successes left, `K - x`.
    left: u64,
    /// Failures drawn, `n - x`.
    misses: u64,
    /// Failures left, `N - K - n + x`.
    rest: u64,
}

#[rustfmt::skip]
impl Table {
    /// The same table with successes and failures exchanged.
    fn mirrored(self) -> Table {
        Table {
            hits: self.misses,
            left: self.rest,
            misses: self.hits,
            rest: self.left,
        }
    }

    /// The same table with what was drawn and what was left exchanged.
    fn exchanged(self) -> Table {
        Table {
            hits: self.left,
            left: self.hits,
            misses: self.rest,
            rest: self.misses,
        }
    }

    /// The logarithm of the probability of the table as an unevaluated sum, from the terms of
    /// Stirling's formula and the deviances of the four counts from their means (Loader 2000).
    fn ln_probability(self) -> (f64, f64) {
        // The smallest count first; the probability is the same.
        let t = if self.left.min(self.rest) < self.hits.min(self.misses) {
            self.exchanged()
        } else {
            self
        };
        let t = if t.misses < t.hits { t.mirrored() } else { t };
        let row = (t.hits + t.left, t.misses + t.rest);
        let column = (t.hits + t.misses, t.left + t.rest);
        let population = internal::split_count(row.0 + row.1);
        let mean = |row: u64, column: u64| {
            let product =
                internal::sum_product(internal::split_count(row), internal::split_count(column));
            internal::sum_quotient(product, population)
        };
        let mean_hits = mean(row.0, column.0);
        let mut small = if t.hits > 0 || t.rest == 0 {
            internal::stirling_term(row.0) - internal::stirling_term(t.left)
                + (internal::stirling_term(column.0) - internal::stirling_term(t.misses))
                - internal::stirling_term(t.hits)
                + (internal::stirling_term(row.1) - internal::stirling_term(t.rest))
                + (internal::stirling_term(column.1) - internal::stirling_term(row.0 + row.1))
        } else {
            let remainder = |k: u64| internal::stirling_remainder(k as f64);
            0.5 * (mean_hits.0 / t.rest as f64).ln_1p()
                + (remainder(row.1) - remainder(t.rest))
                + (remainder(column.1) - remainder(row.0 + row.1))
        };
        let mut small_lo = 0.0;
        for (count, mean) in [
            (t.hits, mean_hits),
            (t.left, mean(row.0, column.1)),
            (t.misses, mean(row.1, column.0)),
            (t.rest, mean(row.1, column.1)),
        ] {
            let (hi, lo) = internal::count_deviance(count, mean);
            let err;
            (small, err) = internal::two_sum(small, -hi);
            small_lo += err - lo;
        }
        internal::two_sum(small, small_lo)
    }

    /// `factor` times the probability of the table.
    fn probability(self, factor: f64) -> f64 {
        let (successes, failures) = (self.hits + self.left, self.misses + self.rest);
        if successes + failures <= 56 {
            factorial::binomial(successes, self.hits) * factorial::binomial(failures, self.misses)
                / factorial::binomial(successes + failures, self.hits + self.misses)
                * factor
        } else {
            let (hi, lo) = self.ln_probability();
            SplitDensity::new(factor, 1.0, (-hi, -lo)).value()
        }
    }

    /// The probability of this value and all smaller ones, for a value not above the mode.
    fn lower_tail(mut self) -> f64 {
        let first = self;
        let mut term = 1.0;
        let mut sum = (1.0, 0.0);
        while self.hits > 0 && self.rest > 0 {
            let ratio = (self.hits as f64 * self.rest as f64)
                / ((self.left + 1) as f64 * (self.misses + 1) as f64);
            term *= ratio;
            let (hi, err) = internal::two_sum(sum.0, term);
            sum = (hi, sum.1 + err);
            if term * ratio <= (1.0 - ratio) * 1e-17 * hi {
                break;
            }
            self = Table {
                hits: self.hits - 1,
                left: self.left + 1,
                misses: self.misses + 1,
                rest: self.rest - 1,
            };
        }
        first.probability(sum.0 + sum.1)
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
            // Successes above x are failures below n - x.
            let (tail, whole) = if x < self.peak() {
                (self.table(x), 0.0)
            } else {
                (self.table(x + 1).mirrored(), 1.0)
            };
            (whole - tail.lower_tail()).abs()
        }
    }

    fn sf(&self, x: u64) -> f64 {
        if x < self.min() {
            1.0
        } else if x >= self.max() {
            0.0
        } else {
            let (tail, whole) = if x < self.peak() {
                (self.table(x), 1.0)
            } else {
                (self.table(x + 1).mirrored(), 0.0)
            };
            (whole - tail.lower_tail()).abs()
        }
    }
}

#[rustfmt::skip]
impl Min<u64> for Hypergeometric {
    fn min(&self) -> u64 {
        // n + K need not fit in 64 bits.
        self.draws.saturating_sub(self.population - self.successes)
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
        if x < self.min() || x > self.max() {
            0.0
        } else if self.min() == self.max() {
            1.0
        } else {
            self.table(x).probability(1.0)
        }
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        if x < self.min() || x > self.max() {
            f64::NEG_INFINITY
        } else if self.min() == self.max() {
            0.0
        } else {
            self.table(x).ln_probability().0
        }
    }
}

#[rustfmt::skip]
impl Mode<Option<u64>> for Hypergeometric {
    fn mode(&self) -> Option<u64> {
        Some(self.peak())
    }
}
