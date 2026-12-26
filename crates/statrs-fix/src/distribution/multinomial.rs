//! The multinomial distribution's probabilities in Loader's form, for weights of any size
//! (finding 081).

use super::internal;
use nalgebra::{Dim, Dyn, OVector};
use statrs::distribution::{Discrete, MultinomialError};

/// The counts of `n` trials with given probabilities, as `statrs::distribution::Multinomial`.
#[derive(Debug, Clone, PartialEq)]
#[rustfmt::skip]
pub struct Multinomial<D>
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>,
{
    /// normalized probabilities for each species
    p: OVector<f64, D>,
    /// what completes each `p`: its rounding error, or where `p` is no normal
    /// number, 2^64 times the square root of the probability
    p_rest: OVector<f64, D>,
    /// count of trials
    n: u64,
}

#[rustfmt::skip]
impl Multinomial<Dyn> {
    /// The distribution of `n` trials with the weights `p`, which need not add up to 1; an error if there
    /// are fewer than two, they are all 0, or one is NaN, infinite or negative.
    pub fn new(p: Vec<f64>, n: u64) -> Result<Self, MultinomialError> {
        Self::new_from_nalgebra(p.into(), n)
    }
}

#[rustfmt::skip]
impl<D> Multinomial<D>
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>,
{
    /// As `new`, from nalgebra's vector.
    pub fn new_from_nalgebra(mut p: OVector<f64, D>, n: u64) -> Result<Self, MultinomialError> {
        if p.len() < 2 {
            return Err(MultinomialError::NotEnoughProbabilities);
        }

        if p.iter().any(|val| !(0.0..=f64::MAX).contains(val)) {
            return Err(MultinomialError::ProbabilityInvalid);
        }

        if p.iter().all(|&val| val == 0.0) {
            return Err(MultinomialError::ProbabilitySumZero);
        }

        let (unit, total) = internal::total_weight(p.iter().copied());
        let mut p_rest = p.clone();
        for (val, rest) in p.iter_mut().zip(p_rest.iter_mut()) {
            (*val, *rest) = internal::weight_ratio(*val, unit, total);
        }
        Ok(Self { p, p_rest, n })
    }
}

#[rustfmt::skip]
impl<D> Discrete<&OVector<u64, D>, f64> for Multinomial<D>
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>,
{
    fn pmf(&self, x: &OVector<u64, D>) -> f64 {
        let (hi, lo) = ln_pmf_split(self, x);
        let pmf = hi.exp();
        pmf.mul_add(lo, pmf)
    }

    fn ln_pmf(&self, x: &OVector<u64, D>) -> f64 {
        ln_pmf_split(self, x).0
    }
}

/// The multinomial log pmf as an unevaluated sum `hi + lo`, or `-inf` and 0.
#[rustfmt::skip]
fn ln_pmf_split<D>(dist: &Multinomial<D>, x: &OVector<u64, D>) -> (f64, f64)
where
    D: Dim,
    nalgebra::DefaultAllocator: nalgebra::allocator::Allocator<D>,
{
    if dist.p.len() != x.len() {
        panic!("Expected x and p to have equal lengths.");
    }
    if x.iter().map(|&xi| u128::from(xi)).sum::<u128>() != u128::from(dist.n) {
        return (f64::NEG_INFINITY, 0.0);
    }
    let n = internal::split_count(dist.n);
    let mut sum = (internal::stirling_term(dist.n), 0.0);
    for ((&xi, &p), &rest) in x.iter().zip(dist.p.iter()).zip(dist.p_rest.iter()) {
        let deviance = if p.is_normal() {
            internal::count_deviance(xi, internal::sum_product(n, (p, rest)))
        } else if xi == 0 {
            let root = rest / 18446744073709551616.0;
            (n.0 * root * root, 0.0)
        } else if rest == 0.0 {
            return (f64::NEG_INFINITY, 0.0);
        } else {
            let k = xi as f64;
            (k * ((k / n.0).ln() - internal::ln_of_root(rest) - 1.0), 0.0)
        };
        for term in [internal::stirling_term(xi), deviance.0, deviance.1] {
            let (hi, err) = internal::two_sum(sum.0, -term);
            sum = (hi, sum.1 + err);
        }
    }
    internal::two_sum(sum.0, sum.1)
}
