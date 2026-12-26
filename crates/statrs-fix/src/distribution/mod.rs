//! The distributions whose cdf and sf call the patched `erfc`, `gamma_lr`,
//! `gamma_ur` or `beta_reg`, and statrs's `DiscreteCDF` trait with the
//! patched default `inverse_cdf` (finding 066), which the discrete ones
//! implement.

use num_traits::{Float, Num, NumAssignOps};
use statrs::statistics::{Max, Min};

pub mod bernoulli;
pub mod beta;
pub mod binomial;
pub mod chi;
pub mod chi_squared;
pub mod discrete_uniform;
pub mod erlang;
pub mod fisher_snedecor;
pub mod gamma;
pub mod hypergeometric;
pub(crate) mod internal;
pub mod inverse_gamma;
pub mod log_normal;
pub mod multivariate_normal;
pub mod multivariate_students_t;
pub mod negative_binomial;
pub mod normal;
pub mod poisson;
pub mod students_t;

pub use bernoulli::Bernoulli;
pub use beta::Beta;
pub use binomial::Binomial;
pub use chi::Chi;
pub use chi_squared::ChiSquared;
pub use discrete_uniform::DiscreteUniform;
pub use erlang::Erlang;
pub use fisher_snedecor::FisherSnedecor;
pub use gamma::Gamma;
pub use hypergeometric::Hypergeometric;
pub use inverse_gamma::InverseGamma;
pub use log_normal::LogNormal;
pub use multivariate_normal::MultivariateNormal;
pub use multivariate_students_t::MultivariateStudent;
pub use negative_binomial::NegativeBinomial;
pub use normal::Normal;
pub use poisson::Poisson;
pub use students_t::StudentsT;

/// statrs's `DiscreteCDF` trait (`statrs::distribution::DiscreteCDF`), with
/// the default `inverse_cdf` of fix 0005: an overflow-free bracket and
/// bisection on the cdf whose answer, above the median, is checked with the
/// survival function against 1 - p (and searched again on it when wrong).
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
}
