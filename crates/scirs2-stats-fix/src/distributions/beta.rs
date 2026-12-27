//! `scirs2_stats::distributions::beta` with the fix: everything but the moments and the draws.

use crate::error::{StatsError, StatsResult};
use crate::incomplete_beta::{density, quantile, tails};
use crate::traits::{ContinuousCDF, ContinuousDistribution};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::random::Beta as RandBeta;
use std::fmt::Debug;

/// Helper to convert f64 constants to generic Float type
#[inline(always)]
#[rustfmt::skip]
fn const_f64<F: Float + NumCast>(value: f64) -> F {
    F::from(value).expect("Failed to convert constant to target float type")
}

/// Beta distribution structure
#[rustfmt::skip]
#[allow(dead_code)] // `rand_distr` is for the random draws, which are not copied
pub struct Beta<F: Float> {
    /// Shape parameter alpha (α) - first shape parameter
    pub alpha: F,
    /// Shape parameter beta (β) - second shape parameter
    pub beta: F,
    /// Location parameter
    pub loc: F,
    /// Scale parameter
    pub scale: F,
    /// Random number generator for this distribution
    rand_distr: RandBeta,
}

#[rustfmt::skip]
impl<F: Float + NumCast + Debug + std::fmt::Display> Beta<F> {
    /// Create a new beta distribution with given alpha, beta, location, and scale parameters
    ///
    /// # Arguments
    ///
    /// * `alpha` - Shape parameter α > 0
    /// * `beta` - Shape parameter β > 0
    /// * `loc` - Location parameter (default: 0)
    /// * `scale` - Scale parameter (default: 1, must be > 0)
    ///
    /// # Returns
    ///
    /// * A new Beta distribution instance
    pub fn new(alpha: F, beta: F, loc: F, scale: F) -> StatsResult<Self> {
        if alpha <= F::zero() {
            return Err(StatsError::DomainError(
                "Alpha parameter must be positive".to_string(),
            ));
        }

        if beta <= F::zero() {
            return Err(StatsError::DomainError(
                "Beta parameter must be positive".to_string(),
            ));
        }

        if scale <= F::zero() {
            return Err(StatsError::DomainError(
                "Scale parameter must be positive".to_string(),
            ));
        }

        // Convert to f64 for rand_distr
        let alpha_f64 = NumCast::from(alpha).expect("Failed to convert to f64");
        let beta_f64 = NumCast::from(beta).expect("Failed to convert to f64");

        match RandBeta::new(alpha_f64, beta_f64) {
            Ok(rand_distr) => Ok(Beta {
                alpha,
                beta,
                loc,
                scale,
                rand_distr,
            }),
            Err(_) => Err(StatsError::ComputationError(
                "Failed to create beta distribution".to_string(),
            )),
        }
    }

    /// Calculate the probability density function (PDF) at a given point
    ///
    /// # Arguments
    ///
    /// * `x` - The point at which to evaluate the PDF
    ///
    /// # Returns
    ///
    /// * The value of the PDF at the given point
    pub fn pdf(&self, x: F) -> F {
        // Adjust for location and scale
        let x_adj = (x - self.loc) / self.scale;

        if x_adj.is_nan() {
            return F::nan();
        }

        // If x is outside [loc, loc+scale], PDF is 0
        // Special case for alpha=1, beta=1 (uniform)
        if self.alpha == F::one() && self.beta == F::one() {
            if x_adj < F::zero() || x_adj > F::one() {
                return F::zero();
            }
            return F::one() / self.scale;
        }

        // For all other cases
        if x_adj < F::zero() || x_adj > F::one() {
            return F::zero();
        }

        // x^(α-1) * (1-x)^(β-1) / B(α,β), without differences of large logarithms.
        let (Some((x, y, a, b)), Some(scale)) =
            (self.terms(x_adj), <f64 as NumCast>::from(self.scale))
        else {
            return F::nan();
        };
        F::from(density(a, b, x, y) / scale).unwrap_or_else(F::nan)
    }

    /// Calculate the cumulative distribution function (CDF) at a given point
    ///
    /// # Arguments
    ///
    /// * `x` - The point at which to evaluate the CDF
    ///
    /// # Returns
    ///
    /// * The value of the CDF at the given point
    pub fn cdf(&self, x: F) -> F {
        // Adjust for location and scale
        let x_adj = (x - self.loc) / self.scale;

        // If x is less than loc, CDF is 0
        if x_adj < F::zero() {
            return F::zero();
        }

        // If x is greater than loc+scale, CDF is 1
        if x_adj > F::one() {
            return F::one();
        }

        // Special case for x=0 or x=1
        if x_adj == F::zero() {
            return F::zero();
        }
        if x_adj == F::one() {
            return F::one();
        }

        // Special case for uniform distribution
        if self.alpha == F::one() && self.beta == F::one() {
            return x_adj; // CDF = x for uniform on [0,1]
        }

        // CDF is the regularized incomplete beta function I_x(α,β)
        let Some((x, y, a, b)) = self.terms(x_adj) else {
            return F::nan();
        };
        F::from(tails(a, b, x, y).0).unwrap_or_else(F::nan)
    }

    /// Survival function `P(X > x) = 1 - CDF(x)`, evaluated directly.
    ///
    /// Computing `1 - cdf(x)` loses every digit once the CDF rounds to 1
    /// (e.g. beyond ~8 standard deviations for a normal), so the upper tail is
    /// computed from its own closed or regularized form instead.
    pub fn sf(&self, x: F) -> F {
        let x_adj = (x - self.loc) / self.scale;
        if x_adj <= F::zero() {
            return F::one();
        }
        if x_adj >= F::one() {
            return F::zero();
        }
        let Some((x, y, a, b)) = self.terms(x_adj) else {
            return F::nan();
        };
        F::from(tails(a, b, x, y).1).unwrap_or_else(F::nan)
    }

    /// Inverse of the cumulative distribution function (quantile function)
    ///
    /// # Arguments
    ///
    /// * `p` - Probability value (between 0 and 1)
    ///
    /// # Returns
    ///
    /// * The value x such that CDF(x) = p
    pub fn ppf(&self, p: F) -> StatsResult<F> {
        if p < F::zero() || p > F::one() {
            return Err(StatsError::DomainError(
                "Probability must be between 0 and 1".to_string(),
            ));
        }

        // Special cases
        if p == F::zero() {
            return Ok(self.loc);
        }
        if p == F::one() {
            return Ok(self.loc + self.scale);
        }

        // For the symmetric case where alpha = beta
        if self.alpha == self.beta {
            // Symmetric around 0.5
            if p == const_f64::<F>(0.5) {
                return Ok(self.loc + self.scale * const_f64::<F>(0.5));
            }
        }

        self.quantile_from_tails(p, false)
    }

    /// The standardized `x`, `1 - x` and the two shapes, in `f64`.
    fn terms(&self, x: F) -> Option<(f64, f64, f64, f64)> {
        let x = <f64 as NumCast>::from(x)?;
        Some((
            x,
            1.0 - x,
            <f64 as NumCast>::from(self.alpha)?,
            <f64 as NumCast>::from(self.beta)?,
        ))
    }

    /// The number with the probability `tail` in (0, 1) below it, or beyond it where `upper`.
    fn quantile_from_tails(&self, tail: F, upper: bool) -> StatsResult<F> {
        let (Some(tail), Some(a), Some(b)) = (
            <f64 as NumCast>::from(tail),
            <f64 as NumCast>::from(self.alpha),
            <f64 as NumCast>::from(self.beta),
        ) else {
            return Ok(F::nan());
        };
        let rest = 1.0 - tail;
        let (p, q) = if upper { (rest, tail) } else { (tail, rest) };
        let x = F::from(quantile(a, b, p, q).x).unwrap_or_else(F::nan);
        Ok(self.loc + x * self.scale)
    }
}

#[rustfmt::skip]
impl<F: Float + NumCast + Debug + std::fmt::Display> ContinuousDistribution<F> for Beta<F> {
    /// Calculate the probability density function (PDF) at a given point
    fn pdf(&self, x: F) -> F {
        self.pdf(x)
    }

    /// Calculate the cumulative distribution function (CDF) at a given point
    fn cdf(&self, x: F) -> F {
        self.cdf(x)
    }

    /// Calculate the inverse cumulative distribution function (quantile function)
    fn ppf(&self, p: F) -> StatsResult<F> {
        self.ppf(p)
    }
}

#[rustfmt::skip]
impl<F: Float + NumCast + Debug + std::fmt::Display> ContinuousCDF<F> for Beta<F> {
    /// Direct upper tail (see the inherent `sf`), not `1 - cdf`.
    fn sf(&self, x: F) -> F {
        Beta::sf(self, x)
    }

    /// Solved from `q` itself, not as `ppf(1 - q)`, which has no digit of a small `q`.
    fn isf(&self, q: F) -> StatsResult<F> {
        if q < F::zero() || q > F::one() {
            return Err(StatsError::DomainError(
                "Probability must be between 0 and 1".to_string(),
            ));
        }
        if q == F::zero() {
            return Ok(self.loc + self.scale);
        }
        if q == F::one() {
            return Ok(self.loc);
        }
        self.quantile_from_tails(q, true)
    }
}
