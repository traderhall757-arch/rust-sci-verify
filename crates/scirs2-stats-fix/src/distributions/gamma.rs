//! `scirs2_stats::distributions::gamma` with the fix: everything but the moments and the draws.

use crate::error::{StatsError, StatsResult};
use crate::incomplete_gamma::{density, quantile, tails};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::random::Gamma as RandGamma;
use std::fmt::Debug;

/// Gamma distribution structure
#[rustfmt::skip]
#[allow(dead_code)] // `rand_distr` is for the random draws, which are not copied
pub struct Gamma<F: Float + Send + Sync> {
    /// Shape parameter (k or α) - determines the shape of the distribution
    pub shape: F,
    /// Scale parameter (θ) - inverse of the rate parameter (β)
    pub scale: F,
    /// Location parameter - shifts the distribution
    pub loc: F,
    /// Random number generator for this distribution
    rand_distr: RandGamma<f64>,
}

#[rustfmt::skip]
impl<F: Float + NumCast + Debug + Send + Sync + 'static + std::fmt::Display> Gamma<F> {
    /// Create a new gamma distribution with given shape, scale, and location parameters
    ///
    /// # Arguments
    ///
    /// * `shape` - Shape parameter (k or α) > 0
    /// * `scale` - Scale parameter (θ) > 0
    /// * `loc` - Location parameter
    ///
    /// # Returns
    ///
    /// * A new Gamma distribution instance
    pub fn new(shape: F, scale: F, loc: F) -> StatsResult<Self> {
        if shape <= F::zero() {
            return Err(StatsError::DomainError(
                "Shape parameter must be positive".to_string(),
            ));
        }

        if scale <= F::zero() {
            return Err(StatsError::DomainError(
                "Scale parameter must be positive".to_string(),
            ));
        }

        // Convert to f64 for rand_distr
        let shape_f64 = NumCast::from(shape).expect("Failed to convert to f64");
        let scale_f64 = NumCast::from(scale).expect("Failed to convert to f64");

        // rand_distr uses shape and scale parameters directly
        // FIXED: Previous bug passed 1.0/scale_f64 (rate), but rand_distr expects scale
        match RandGamma::new(shape_f64, scale_f64) {
            Ok(rand_distr) => Ok(Gamma {
                shape,
                scale,
                loc,
                rand_distr,
            }),
            Err(_) => Err(StatsError::ComputationError(
                "Failed to create gamma distribution".to_string(),
            )),
        }
    }

    /// Standardized argument `z = (x - loc) / scale` and the shape, in `f64`.
    fn standardize(&self, x: F) -> Option<(f64, f64)> {
        let z: f64 = NumCast::from((x - self.loc) / self.scale)?;
        let shape: f64 = NumCast::from(self.shape)?;
        Some((z, shape))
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
        // PDF = z^(shape-1) e^(-z) / (Gamma(shape) * scale) with
        // z = (x - loc) / scale, evaluated through the shared prefix
        // z^shape e^(-z) / Gamma(shape) (see `incomplete_gamma`), which stays
        // finite and accurate for large shapes (cool-japan/scirs#131 defect
        // class) and keeps the SciPy limits at z = 0.
        let Some((z, shape)) = self.standardize(x) else {
            return F::nan();
        };
        let Some(scale) = <f64 as NumCast>::from(self.scale) else {
            return F::nan();
        };
        F::from(density(shape, z) / scale).unwrap_or_else(F::nan)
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
        // CDF = P(shape, (x - loc) / scale), the regularized lower incomplete
        // gamma function. No shape-specific shortcuts: the former
        // `1 - exp(-x/scale)` for shape 1 lost ~1e-4 relative accuracy at
        // p = 1e-12.
        let Some((z, shape)) = self.standardize(x) else {
            return F::nan();
        };
        F::from(tails(shape, z).0).unwrap_or_else(F::nan)
    }

    /// Survival function `P(X > x) = 1 - CDF(x)`, evaluated directly.
    ///
    /// Computing `1 - cdf(x)` loses every digit once the CDF rounds to 1
    /// (e.g. beyond ~8 standard deviations for a normal), so the upper tail is
    /// computed from its own closed or regularized form instead.
    pub fn sf(&self, x: F) -> F {
        // P(X > x) = Q(shape, (x - loc) / scale), from its continued fraction
        // whenever it is the smaller tail.
        let Some((z, shape)) = self.standardize(x) else {
            return F::nan();
        };
        F::from(tails(shape, z).1).unwrap_or_else(F::nan)
    }

    /// Solve for the quantile whose lower / upper tail probabilities are
    /// `p` / `q` (`p + q = 1`; the smaller one must be exact).
    fn quantile_from_tails(&self, p: f64, q: f64) -> StatsResult<F> {
        let shape: f64 = NumCast::from(self.shape).ok_or_else(|| {
            StatsError::ComputationError("shape is not representable as f64".to_string())
        })?;
        let z = quantile(shape, p, q);
        if z.is_nan() {
            // Valid inputs reach here, so NaN means the kernel did not
            // converge: report it instead of returning a non-answer.
            return Err(StatsError::ComputationError(
                "gamma quantile iteration did not converge".to_string(),
            ));
        }
        let z_f: F = F::from(z).ok_or_else(|| {
            StatsError::ComputationError("quantile is not representable".to_string())
        })?;
        Ok(self.loc + self.scale * z_f)
    }

    /// Inverse of the cumulative distribution function (quantile function)
    ///
    /// One algorithm for every shape (see `scirs2_core::numeric::gammainc::standard_quantile`):
    /// a safeguarded Newton iteration on the logarithm of the smaller tail
    /// probability, with a relative stopping rule. Lower quantiles are matched
    /// against `p` and upper quantiles against `1 - p`, which is exact for
    /// `p >= 0.5`, so both tails are resolved to near machine precision.
    ///
    /// Edge cases follow `scipy.stats.gamma.ppf`: `ppf(0) = loc`,
    /// `ppf(1) = inf`, `ppf(nan) = nan`; probabilities outside `[0, 1]` (NaN
    /// in SciPy) are reported as a `DomainError`.
    ///
    /// # Arguments
    ///
    /// * `p` - Probability value (between 0 and 1)
    ///
    /// # Returns
    ///
    /// * The value x such that CDF(x) = p
    pub fn ppf(&self, p: F) -> StatsResult<F> {
        if p.is_nan() {
            return Ok(F::nan());
        }
        if p < F::zero() || p > F::one() {
            return Err(StatsError::DomainError(
                "Probability must be between 0 and 1".to_string(),
            ));
        }
        if p == F::zero() {
            return Ok(self.loc);
        }
        if p == F::one() {
            return Ok(F::infinity());
        }
        let p_f64: f64 = NumCast::from(p).ok_or_else(|| {
            StatsError::ComputationError("probability is not representable as f64".to_string())
        })?;
        // For p >= 0.5, 1 - p is exact (Sterbenz) and is the solved-for tail.
        self.quantile_from_tails(p_f64, 1.0 - p_f64)
    }

    /// Inverse survival function: the `x` with `sf(x) = q`.
    ///
    /// Solved from `q` directly (not as `ppf(1 - q)`), so upper quantiles for
    /// tiny `q` keep full accuracy. Edge cases mirror [`Gamma::ppf`]:
    /// `isf(0) = inf`, `isf(1) = loc`, `isf(nan) = nan`, and `q` outside
    /// `[0, 1]` is a `DomainError`.
    pub fn isf(&self, q: F) -> StatsResult<F> {
        if q.is_nan() {
            return Ok(F::nan());
        }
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
        let q_f64: f64 = NumCast::from(q).ok_or_else(|| {
            StatsError::ComputationError("probability is not representable as f64".to_string())
        })?;
        // For q >= 0.5, 1 - q is exact and is the solved-for tail.
        self.quantile_from_tails(1.0 - q_f64, q_f64)
    }
}
