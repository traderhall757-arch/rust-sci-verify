//! `scirs2_stats::distributions::chi_square` with the fix: construction, `cdf` and `sf`.

use crate::error::{StatsError, StatsResult};
use scirs2_core::numeric::gammainc::{chi2_cdf, chi2_sf};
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

    /// Calculate the cumulative distribution function (CDF) at a given point
    ///
    /// # Arguments
    ///
    /// * `x` - The point at which to evaluate the CDF
    ///
    /// # Returns
    ///
    /// * The value of the CDF at the given point
    ///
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
        F::from(chi2_cdf(x_std, df)).unwrap_or_else(F::nan)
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
        F::from(chi2_sf(x_std, df)).unwrap_or_else(F::nan)
    }
}
