//! The categorical distribution for weights of any size, with the probabilities after each
//! category (finding 077), and its quantile (finding 078).

use super::{DiscreteCDF, internal};
use statrs::distribution::{CategoricalError, Discrete};
use statrs::statistics::{Max, Min};

/// Categories with given weights, as `statrs::distribution::Categorical`.
#[derive(Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Categorical {
    norm_pmf: Vec<f64>,
    norm_cdf: Vec<f64>,
    /// `norm_sf[i]` is the sum of the probabilities after the `i`th, which
    /// `1 - norm_cdf[i]` would round.
    norm_sf: Vec<f64>,
    /// The index and the logarithm of each probability that is not 0 but too
    /// small for a normal `f64`.
    ln_tiny: Vec<(usize, f64)>,
}

#[rustfmt::skip]
impl Categorical {
    /// The distribution with the weights `prob_mass`, which need not add up to 1; an error if there are
    /// none, they are all 0, or one is NaN, infinite or negative.
    pub fn new(prob_mass: &[f64]) -> Result<Categorical, CategoricalError> {
        if prob_mass.is_empty() {
            return Err(CategoricalError::ProbMassEmpty);
        }

        if prob_mass.iter().any(|p| !(0.0..=f64::MAX).contains(p)) {
            return Err(CategoricalError::ProbMassHasInvalidElements);
        }
        if prob_mass.iter().all(|&p| p == 0.0) {
            return Err(CategoricalError::ProbMassSumZero);
        }

        // The running sums keep their rounding errors, so that those of many
        // categories are as good as those of a few.
        let (unit, total) = internal::total_weight(prob_mass.iter().copied());
        let share = |sum: &mut (f64, f64), prob: f64| {
            let (hi, err) = internal::two_sum(sum.0, unit * prob);
            *sum = (hi, sum.1 + err);
            let (share, rest) = internal::sum_quotient(*sum, total);
            share + rest
        };

        let mut norm_cdf = Vec::with_capacity(prob_mass.len());
        let mut norm_pmf = Vec::with_capacity(prob_mass.len());
        let mut norm_sf = Vec::with_capacity(prob_mass.len());
        let mut ln_tiny = Vec::new();

        let mut below = (0.0, 0.0);
        for (i, &prob) in prob_mass.iter().enumerate() {
            norm_cdf.push(share(&mut below, prob));
            let (p, rest) = internal::weight_ratio(prob, unit, total);
            norm_pmf.push(p);
            if prob > 0.0 && !p.is_normal() {
                ln_tiny.push((i, internal::ln_of_root(rest)));
            }
        }
        let mut above = (0.0, 0.0);
        for &prob in prob_mass.iter().rev() {
            norm_sf.push((above.0 + above.1) / total.0);
            share(&mut above, prob);
        }
        norm_sf.reverse();

        Ok(Categorical {
            norm_pmf,
            norm_cdf,
            norm_sf,
            ln_tiny,
        })
    }

    /// The first index `i` such that `norm_cdf[i] >= x`.
    fn locate(&self, x: f64) -> u64 {
        self.norm_cdf.partition_point(|&cdf| cdf < x) as u64
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Categorical {
    fn cdf(&self, x: u64) -> f64 {
        *self.norm_cdf.get(x as usize).unwrap_or(&1.0)
    }

    fn sf(&self, x: u64) -> f64 {
        *self.norm_sf.get(x as usize).unwrap_or(&0.0)
    }

    fn inverse_cdf(&self, x: f64) -> u64 {
        if !(0.0..=1.0).contains(&x) {
            panic!("x must be in [0, 1]")
        }

        if x == 1.0 {
            (0..=self.max())
                .rev()
                .find(|&i| self.ln_pmf(i) > f64::NEG_INFINITY)
                .unwrap_or(0)
        } else if x > 0.5 {
            self.norm_sf.partition_point(|&sf| sf > 1.0 - x) as u64
        } else {
            self.locate(x)
        }
    }
}

#[rustfmt::skip]
impl Min<u64> for Categorical {
    fn min(&self) -> u64 {
        0
    }
}

#[rustfmt::skip]
impl Max<u64> for Categorical {
    fn max(&self) -> u64 {
        self.norm_cdf.len() as u64 - 1
    }
}

#[rustfmt::skip]
impl Discrete<u64, f64> for Categorical {
    fn pmf(&self, x: u64) -> f64 {
        *self.norm_pmf.get(x as usize).unwrap_or(&0.0)
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        let p = self.pmf(x);
        if p > 0.5 {
            // The logarithm of a number near 1 is that of what is missing.
            let below = if x == 0 { 0.0 } else { self.cdf(x - 1) };
            (-(below + self.sf(x))).ln_1p()
        } else if p.is_normal() {
            p.ln()
        } else {
            self.ln_tiny
                .binary_search_by_key(&x, |&(i, _)| i as u64)
                .map_or(f64::NEG_INFINITY, |i| self.ln_tiny[i].1)
        }
    }
}
