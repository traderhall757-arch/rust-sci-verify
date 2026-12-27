//! The distributions whose cdf and sf call the patched `erfc`, `gamma_lr`,
//! `gamma_ur` or `beta_reg`, or that part 11 of the patch changes, and statrs's
//! `DiscreteCDF` and `ContinuousCDF` traits with the patched default `inverse_cdf`
//! (findings 066 and 117), which the discrete ones and those of part 11 implement.

use num_traits::{Float, Num, NumAssignOps};
use statrs::statistics::{Max, Min};

pub mod bernoulli;
pub mod beta;
pub mod binomial;
pub mod categorical;
pub mod cauchy;
pub mod chi;
pub mod chi_squared;
pub mod dirac;
pub mod dirichlet;
pub mod discrete_uniform;
pub mod empirical;
pub mod erlang;
pub mod exponential;
pub mod fisher_snedecor;
pub mod gamma;
pub mod geometric;
pub mod gumbel;
pub mod hypergeometric;
pub(crate) mod internal;
pub mod inverse_gamma;
pub mod laplace;
pub mod levy;
pub mod log_normal;
pub mod multinomial;
pub mod multivariate_normal;
pub mod multivariate_students_t;
pub mod negative_binomial;
pub mod normal;
pub mod pareto;
pub mod poisson;
pub mod students_t;
pub mod triangular;
pub mod uniform;
pub mod weibull;

pub use bernoulli::Bernoulli;
pub use beta::Beta;
pub use binomial::Binomial;
pub use categorical::Categorical;
pub use cauchy::Cauchy;
pub use chi::Chi;
pub use chi_squared::ChiSquared;
pub use dirac::Dirac;
pub use dirichlet::Dirichlet;
pub use discrete_uniform::DiscreteUniform;
pub use empirical::Empirical;
pub use erlang::Erlang;
pub use exponential::Exp;
pub use fisher_snedecor::FisherSnedecor;
pub use gamma::Gamma;
pub use geometric::Geometric;
pub use gumbel::Gumbel;
pub use hypergeometric::Hypergeometric;
pub use inverse_gamma::InverseGamma;
pub use laplace::Laplace;
pub use levy::Levy;
pub use log_normal::LogNormal;
pub use multinomial::Multinomial;
pub use multivariate_normal::MultivariateNormal;
pub use multivariate_students_t::MultivariateStudent;
pub use negative_binomial::NegativeBinomial;
pub use normal::Normal;
pub use pareto::Pareto;
pub use poisson::Poisson;
pub use students_t::StudentsT;
pub use triangular::Triangular;
pub use uniform::Uniform;
pub use weibull::Weibull;

/// What the `try_inverse_cdf` methods return where there is no quantile: statrs's error with the
/// second variant of part 13.
#[derive(Copy, Clone, PartialEq, Eq, Debug, Hash)]
#[non_exhaustive]
#[rustfmt::skip]
pub enum InverseCdfError {
    /// The argument `p` is outside the closed interval `[0, 1]`.
    ArgumentOutOfRange,

    /// The quantile is infinite, or larger than the largest number of its type.
    QuantileOutOfRange,
}

/// statrs's `DiscreteCDF` trait (`statrs::distribution::DiscreteCDF`), with
/// the default `inverse_cdf` of fix 0005: an overflow-free bracket and
/// bisection on the cdf whose answer, above the median, is checked with the
/// survival function against 1 - p (and searched again on it when wrong), and the
/// `try_inverse_cdf` of part 13.
#[rustfmt::skip]
pub trait DiscreteCDF<K: Sized + Num + Ord + Clone + NumAssignOps, T: Float>:
    Min<K> + Max<K>
{
    /// The cumulative distribution function at `x`.
    fn cdf(&self, x: K) -> T;

    /// The survival function at `x`.
    fn sf(&self, x: K) -> T {
        T::one() - self.cdf(x)
    }

    /// The smallest `k` with `cdf(k) >= p`; panics unless `p` is in [0, 1].
    fn inverse_cdf(&self, p: T) -> K {
        if !(T::zero()..=T::one()).contains(&p) {
            panic!("p must be on [0, 1]")
        }
        let min = self.min();
        let max = self.max();
        if p == T::one() {
            return if self.sf(min.clone()) <= T::zero() {
                min
            } else {
                max
            };
        }
        let by_cdf = |k: &K| self.cdf(k.clone()) >= p;
        let k = internal::integral_quantile(by_cdf, min.clone(), max.clone());
        if p <= T::from(0.5).unwrap() {
            return k;
        }
        let q = T::one() - p;
        let by_sf = |k: &K| self.sf(k.clone()) <= q;
        if by_sf(&k) && (k == min || !by_sf(&(k.clone() - K::one()))) {
            k
        } else {
            internal::integral_quantile(by_sf, min, max)
        }
    }

    /// The quantile, or an error if `p` is not in [0, 1] or no number of the type `K` is the
    /// answer (finding 069).
    fn try_inverse_cdf(&self, p: T) -> Result<K, InverseCdfError> {
        if !(T::zero()..=T::one()).contains(&p) {
            return Err(InverseCdfError::ArgumentOutOfRange);
        }
        let k = self.inverse_cdf(p);
        if k == self.max() && self.cdf(k.clone()) < p {
            Err(InverseCdfError::QuantileOutOfRange)
        } else {
            Ok(k)
        }
    }
}

/// statrs's `ContinuousCDF` trait (`statrs::distribution::ContinuousCDF`), with the
/// default `inverse_cdf` and `try_inverse_cdf` of part 11: a search in the logarithm
/// of `x` that reaches quantiles of any size, and an error for a `p` outside [0, 1]; and the
/// `ln_cdf` and `ln_sf` of part 16 (finding 055).
#[rustfmt::skip]
pub trait ContinuousCDF<K: Float, T: Float>: Min<K> + Max<K> {
    /// The cumulative distribution function at `x`.
    fn cdf(&self, x: K) -> T;

    /// The survival function at `x`.
    fn sf(&self, x: K) -> T {
        T::one() - self.cdf(x)
    }

    /// The logarithm of the cdf, from the smaller of the cdf and the survival function.
    fn ln_cdf(&self, x: K) -> T {
        internal::ln_of_smaller(self.cdf(x), self.sf(x))
    }

    /// The logarithm of the survival function, from the smaller of the two.
    fn ln_sf(&self, x: K) -> T {
        internal::ln_of_smaller(self.sf(x), self.cdf(x))
    }

    /// The smallest `x` with `cdf(x) >= p`; panics unless `p` is in [0, 1].
    fn inverse_cdf(&self, p: T) -> K {
        if !(T::zero()..=T::one()).contains(&p) {
            panic!("p must be in [0, 1]")
        }
        if p == T::zero() {
            return self.min();
        };
        if p == T::one() {
            return self.max();
        };
        let q = T::one() - p;
        if q < p {
            internal::real_quantile(|x| self.sf(x) <= q, self.min(), self.max())
        } else {
            internal::real_quantile(|x| self.cdf(x) >= p, self.min(), self.max())
        }
    }

    /// The quantile, or an error unless `p` is in [0, 1].
    fn try_inverse_cdf(&self, p: T) -> Result<K, InverseCdfError> {
        if (T::zero()..=T::one()).contains(&p) {
            Ok(self.inverse_cdf(p))
        } else {
            Err(InverseCdfError::ArgumentOutOfRange)
        }
    }
}
