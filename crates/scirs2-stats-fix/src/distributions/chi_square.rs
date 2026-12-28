//! `scirs2_stats::distributions::chi_square` with the fix: everything but the moments and the draws.

use crate::error::{StatsError, StatsResult};
use crate::incomplete_gamma::{density, quantile, tails};
use crate::traits::{ContinuousCDF, ContinuousDistribution};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::random::ChiSquared as RandChiSquared;

/// Chi-square distribution structure
#[rustfmt::skip]
#[allow(dead_code)] // `rand_distr` is for the random draws, which are not copied
pub struct ChiSquare<F: Float + Send + Sync> {
    /// Degrees of freedom
    pub df: F,
    /// Location parameter
    pub loc: F,
    /// Scale parameter
    pub scale: F,
    /// Random number generator for this distribution
    rand_distr: RandChiSquared<f64>,
}

#[rustfmt::skip]
impl<F: Float + NumCast + Send + Sync + 'static + std::fmt::Display> ChiSquare<F> {
    /// Create a new Chi-square distribution with given degrees of freedom, location, and scale
    ///
    /// # Arguments
    ///
    /// * `df` - Degrees of freedom (> 0)
    /// * `loc` - Location parameter (default: 0)
    /// * `scale` - Scale parameter (default: 1, must be > 0)
    ///
    /// # Returns
    ///
    /// * A new ChiSquare distribution instance
    pub fn new(df: F, loc: F, scale: F) -> StatsResult<Self> {
        if df <= F::zero() {
            return Err(StatsError::DomainError(
                "Degrees of freedom must be positive".to_string(),
            ));
        }

        if scale <= F::zero() {
            return Err(StatsError::DomainError(
                "Scale parameter must be positive".to_string(),
            ));
        }

        // Convert to f64 for rand_distr
        let df_f64 = NumCast::from(df).expect("Failed to convert to f64");

        match RandChiSquared::new(df_f64) {
            Ok(rand_distr) => Ok(ChiSquare {
                df,
                loc,
                scale,
                rand_distr,
            }),
            Err(_) => Err(StatsError::ComputationError(
                "Failed to create Chi-square distribution".to_string(),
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
    #[inline]
    pub fn pdf(&self, x: F) -> F {
        // Standardize the variable
        let x_std = (x - self.loc) / self.scale;

        // Below its support the density is 0; at 0 it has a limit, which is not 0 for up to two
        // degrees of freedom.
        if x_std < F::zero() {
            return F::zero();
        }

        let (Some(x_std), Some(df), Some(scale)) = (
            <f64 as NumCast>::from(x_std),
            <f64 as NumCast>::from(self.df),
            <f64 as NumCast>::from(self.scale),
        ) else {
            return F::nan();
        };
        // Half the density of the gamma distribution with shape df / 2 at x / 2. Where half of x can be
        // rounded, the density is a pure power, and is taken at x.
        let shape = 0.5 * df;
        let value = if x_std <= 0.0 || x_std >= 1e-290 {
            0.5 * density(shape, 0.5 * x_std)
        } else {
            density(shape, x_std) * 0.5f64.powf(shape)
        };
        F::from(value / scale).unwrap_or_else(F::nan)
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
    #[inline]
    pub fn cdf(&self, x: F) -> F {
        // Standardize the variable
        let x_std = (x - self.loc) / self.scale;

        // If x is not positive, CDF is zero (chi-square is only defined for x > 0)
        if x_std <= F::zero() {
            return F::zero();
        }

        // P(X <= x) = P(df/2, x/2), the regularized lower incomplete gamma function.
        let (Some(x_std), Some(df)) = (
            <f64 as NumCast>::from(x_std),
            <f64 as NumCast>::from(self.df),
        ) else {
            return F::nan();
        };
        F::from(tails(0.5 * df, 0.5 * x_std).0).unwrap_or_else(F::nan)
    }

    /// Survival function `P(X > x) = 1 - CDF(x)`, evaluated directly.
    ///
    /// Computing `1 - cdf(x)` loses every digit once the CDF rounds to 1
    /// (e.g. beyond ~8 standard deviations for a normal), so the upper tail is
    /// computed from its own closed or regularized form instead.
    pub fn sf(&self, x: F) -> F {
        let (Some(x_std), Some(df)) = (
            <f64 as NumCast>::from((x - self.loc) / self.scale),
            <f64 as NumCast>::from(self.df),
        ) else {
            return F::nan();
        };
        // P(X > x) = Q(df/2, x/2), the regularized upper incomplete gamma; 1 for x <= 0.
        let x_std = if x_std <= 0.0 { 0.0 } else { x_std };
        F::from(tails(0.5 * df, 0.5 * x_std).1).unwrap_or_else(F::nan)
    }

    /// The number with the probability `tail` in (0, 1) below it, or beyond it where `upper`: twice that of the
    /// gamma distribution with shape `df / 2`.
    fn quantile_from_tails(&self, tail: F, upper: bool) -> StatsResult<F> {
        let (Some(tail), Some(df)) = (
            <f64 as NumCast>::from(tail),
            <f64 as NumCast>::from(self.df),
        ) else {
            return Ok(F::nan());
        };
        let rest = 1.0 - tail;
        let (p, q) = if upper { (rest, tail) } else { (tail, rest) };
        let x = F::from(2.0 * quantile(0.5 * df, p, q)).unwrap_or_else(F::nan);
        Ok(self.loc + x * self.scale)
    }
}

#[rustfmt::skip]
impl<F: Float + NumCast + Send + Sync + 'static + std::fmt::Display> ContinuousDistribution<F>
    for ChiSquare<F>
{
    fn pdf(&self, x: F) -> F {
        // Call the implementation from the struct
        ChiSquare::pdf(self, x)
    }

    fn cdf(&self, x: F) -> F {
        // Call the implementation from the struct
        ChiSquare::cdf(self, x)
    }

    fn ppf(&self, p: F) -> StatsResult<F> {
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
            return Ok(F::infinity());
        }

        self.quantile_from_tails(p, false)
    }
}

#[rustfmt::skip]
impl<F: Float + NumCast + Send + Sync + 'static + std::fmt::Display> ContinuousCDF<F>
    for ChiSquare<F>
{
    /// Direct upper tail (see the inherent `sf`), not `1 - cdf`.
    fn sf(&self, x: F) -> F {
        ChiSquare::sf(self, x)
    }

    /// Solved from `q` itself, not as `ppf(1 - q)`, which has no digit of a small `q`.
    fn isf(&self, q: F) -> StatsResult<F> {
        if q < F::zero() || q > F::one() {
            return Err(StatsError::DomainError(
                "Probability must be between 0 and 1".to_string(),
            ));
        }
        if q == F::zero() {
            return Ok(F::infinity());
        }
        if q == F::one() {
            return Ok(self.loc);
        }
        self.quantile_from_tails(q, true)
    }
}
