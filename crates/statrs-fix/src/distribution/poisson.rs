//! The Poisson distribution's cdf and sf on the patched `gamma_lr` and
//! `gamma_ur` (finding 012), its probabilities in Loader's form (finding 065), and a
//! quantile that reports an error where no count holds it (finding 069).

use super::DiscreteCDF;
use super::InverseCdfError;
use super::internal::{self, SplitDensity};
use crate::function::gamma;
use core::f64::consts as f64_consts;
use statrs::distribution::{Discrete, PoissonError};
use statrs::statistics::{Max, Min};

/// The Poisson distribution, as `statrs::distribution::Poisson` but with the
/// patched `gamma_lr` and `gamma_ur` in its `cdf` and `sf` and its own probabilities.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Poisson {
    lambda: f64,
}

#[rustfmt::skip]
impl Poisson {
    /// A Poisson distribution with mean `lambda`; an error if it is NaN or not
    /// positive.
    pub fn new(lambda: f64) -> Result<Poisson, PoissonError> {
        if lambda.is_nan() || lambda <= 0.0 {
            Err(PoissonError::LambdaInvalid)
        } else {
            Ok(Poisson { lambda })
        }
    }
}

#[rustfmt::skip]
impl DiscreteCDF<u64, f64> for Poisson {
    fn cdf(&self, x: u64) -> f64 {
        gamma::gamma_ur(x as f64 + 1.0, self.lambda)
    }

    fn sf(&self, x: u64) -> f64 {
        gamma::gamma_lr(x as f64 + 1.0, self.lambda)
    }

    fn try_inverse_cdf(&self, p: f64) -> Result<u64, InverseCdfError> {
        internal::unbounded_quantile(self, p)
    }
}

#[rustfmt::skip]
impl Min<u64> for Poisson {
    fn min(&self) -> u64 {
        0
    }
}

#[rustfmt::skip]
impl Max<u64> for Poisson {
    fn max(&self) -> u64 {
        u64::MAX
    }
}

#[rustfmt::skip]
impl Discrete<u64, f64> for Poisson {
    fn pmf(&self, x: u64) -> f64 {
        pmf_split(self.lambda, x).value()
    }

    fn ln_pmf(&self, x: u64) -> f64 {
        pmf_split(self.lambda, x).ln()
    }
}

/// The probability of the count `x` in the form of Loader (2000): a factor from Stirling's
/// formula and the deviance, in which no large terms cancel (finding 065).
#[rustfmt::skip]
fn pmf_split(lambda: f64, x: u64) -> SplitDensity {
    let factor = if x == 0 {
        1.0
    } else {
        let k = x as f64;
        (-internal::stirling_remainder(k)).exp() / (2.0 * f64_consts::PI * k).sqrt()
    };
    SplitDensity {
        factor,
        ln_factor: factor.ln(),
        exponent: if lambda == f64::INFINITY {
            (lambda, 0.0)
        } else {
            internal::count_deviance(x, (lambda, 0.0))
        },
    }
}
