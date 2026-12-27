//! `scirs2_stats::distributions::f` with the fix: everything but the draws.

use crate::error::{StatsError, StatsResult};
use crate::incomplete_beta::{density_by_odds, quantile, tails};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::random::FisherF as RandFisherF;

/// Helper to convert f64 constants to generic Float type
#[inline(always)]
#[rustfmt::skip]
fn const_f64<T: Float + NumCast>(value: f64) -> T {
    T::from(value).expect("Failed to convert constant to target float type")
}

/// F distribution structure
#[rustfmt::skip]
#[allow(dead_code)] // `rand_distr` is for the random draws, which are not copied
pub struct F<T: Float> {
    /// Degrees of freedom for numerator
    pub dfn: T,
    /// Degrees of freedom for denominator
    pub dfd: T,
    /// Location parameter
    pub loc: T,
    /// Scale parameter
    pub scale: T,
    /// Random number generator for this distribution
    rand_distr: RandFisherF<f64>,
}

#[rustfmt::skip]
impl<T: Float + NumCast> F<T> {
    /// Create a new F distribution with given degrees of freedom, location, and scale
    ///
    /// # Arguments
    ///
    /// * `dfn` - Numerator degrees of freedom (> 0)
    /// * `dfd` - Denominator degrees of freedom (> 0)
    /// * `loc` - Location parameter (default: 0)
    /// * `scale` - Scale parameter (default: 1, must be > 0)
    ///
    /// # Returns
    ///
    /// * A new F distribution instance
    pub fn new(dfn: T, dfd: T, loc: T, scale: T) -> StatsResult<Self> {
        if dfn <= T::zero() {
            return Err(StatsError::DomainError(
                "Numerator degrees of freedom must be positive".to_string(),
            ));
        }

        if dfd <= T::zero() {
            return Err(StatsError::DomainError(
                "Denominator degrees of freedom must be positive".to_string(),
            ));
        }

        if scale <= T::zero() {
            return Err(StatsError::DomainError(
                "Scale parameter must be positive".to_string(),
            ));
        }

        // Convert to f64 for rand_distr
        let dfn_f64 = <f64 as NumCast>::from(dfn).expect("Test/example failed");
        let dfd_f64 = <f64 as NumCast>::from(dfd).expect("Test/example failed");

        match RandFisherF::new(dfn_f64, dfd_f64) {
            Ok(rand_distr) => Ok(F {
                dfn,
                dfd,
                loc,
                scale,
                rand_distr,
            }),
            Err(_) => Err(StatsError::ComputationError(
                "Failed to create F distribution".to_string(),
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
    pub fn pdf(&self, x: T) -> T {
        let x_std = (x - self.loc) / self.scale;

        // F is only defined for x >= 0
        if x_std < T::zero() {
            return T::zero();
        }
        // The limit at 0: infinite, 1 or 0
        let two = const_f64::<T>(2.0);
        if x_std == T::zero() && self.dfn <= two {
            let height = if self.dfn == two {
                T::one()
            } else {
                T::infinity()
            };
            return height / self.scale;
        }
        if x_std == T::zero() || x_std == T::infinity() {
            return T::zero();
        }

        let standard = self.in_f64(x_std).map(|(x, d1, d2)| density(x, d1, d2));
        standard.and_then(T::from).unwrap_or_else(T::nan) / self.scale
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
    pub fn cdf(&self, x: T) -> T {
        self.tails(x).0
    }

    /// Survival function `P(X > x) = 1 - CDF(x)`, evaluated directly.
    ///
    /// Computing `1 - cdf(x)` loses every digit once the CDF rounds to 1
    /// (e.g. beyond ~8 standard deviations for a normal), so the upper tail is
    /// computed from its own closed or regularized form instead.
    pub fn sf(&self, x: T) -> T {
        self.tails(x).1
    }

    /// The probabilities up to `x` and beyond it.
    fn tails(&self, x: T) -> (T, T) {
        let x_std = (x - self.loc) / self.scale;
        // F is only defined for x > 0
        if x_std <= T::zero() {
            return (T::zero(), T::one());
        }
        if x_std == T::infinity() {
            return (T::one(), T::zero());
        }
        let Some((x, d1, d2)) = self.in_f64(x_std) else {
            return (T::nan(), T::nan());
        };
        let (lower, upper) = standard_tails(x, d1, d2);
        let convert = |v: f64| T::from(v).unwrap_or_else(T::nan);
        (convert(lower), convert(upper))
    }

    /// `x` and the two degrees of freedom.
    fn in_f64(&self, x: T) -> Option<(f64, f64, f64)> {
        Some((
            <f64 as NumCast>::from(x)?,
            <f64 as NumCast>::from(self.dfn)?,
            <f64 as NumCast>::from(self.dfd)?,
        ))
    }

    /// Percent-point function (inverse CDF / quantile function) at a given probability
    ///
    /// Returns the value `x` such that `CDF(x) = p`, by inverting the
    /// regularized-incomplete-beta relation used by [`F::cdf`]. It is infinite
    /// for `p = 1`.
    ///
    /// # Arguments
    ///
    /// * `p` - Probability value (between 0 and 1)
    ///
    /// # Returns
    ///
    /// * The value `x` such that `CDF(x) = p`
    pub fn ppf(&self, p: T) -> StatsResult<T> {
        if p < T::zero() || p > T::one() {
            return Err(StatsError::DomainError(
                "Probability must be between 0 and 1".to_string(),
            ));
        }

        // p = 0 maps to the (finite) lower boundary of the support: loc.
        if p == T::zero() {
            return Ok(self.loc);
        }

        // The support has no upper end.
        if p == T::one() {
            return Ok(T::infinity());
        }

        // z = d1*x / (d1*x + d2) has the beta distribution with d1/2 and d2/2, and x = d2/d1 * z/(1-z).
        let (Some(p), Some(d1), Some(d2)) = (
            <f64 as NumCast>::from(p),
            <f64 as NumCast>::from(self.dfn),
            <f64 as NumCast>::from(self.dfd),
        ) else {
            return Ok(T::nan());
        };
        let odds = quantile(d1 / 2.0, d2 / 2.0, p, 1.0 - p).odds_times(d2 / d1);
        let x_std = T::from(odds).unwrap_or_else(T::nan);
        Ok(self.loc + x_std * self.scale)
    }
}

/// `z = d1*x / (d1*x + d2)`, which has the beta distribution with `d1/2` and `d2/2`.
#[rustfmt::skip]
struct BetaVariable {
    z: f64,
    /// `1 - z`
    rest: f64,
    /// How much larger the true `ln(z / (1 - z))` is, through the rounding errors of the smaller one of the
    /// two. The probabilities depend on it as strongly as the degrees of freedom are large.
    error: f64,
}

#[rustfmt::skip]
impl BetaVariable {
    fn new(x: f64, d1: f64, d2: f64) -> Self {
        let product = d1 * x;
        let sum = product + d2;
        if product < SMALL || sum > 1.0 / SMALL {
            // The product has left the range of the doubles, or nearly so.
            let odds = d1 / d2 * x;
            return BetaVariable {
                z: if odds < 1.0 { odds / (1.0 + odds) } else { 1.0 },
                rest: 1.0 / (1.0 + odds),
                error: 0.0,
            };
        }
        // The rounding errors of the product and the sum.
        let product_error = d1.mul_add(x, -product);
        let part = sum - product;
        let sum_error = (product - (sum - part)) + (d2 - part) + product_error;
        let (z, rest) = (product / sum, d2 / sum);
        // d1*x*(1 - z) - d2*z, which is 0 for the true z.
        let excess = if z <= rest {
            z.mul_add(-sum, product) + (product_error - sum_error * z)
        } else {
            rest.mul_add(sum, -d2) + sum_error * rest
        };
        BetaVariable {
            z,
            rest,
            error: excess / (d2 * z),
        }
    }
}

/// For `z` below `SMALL` the lower tail is a pure power of `x`, and is taken at `x * LIFT`, where all products
/// are normal numbers; the upper tail likewise for such a `1 - z`.
#[rustfmt::skip]
const SMALL: f64 = 1e-290;

/// 2^200
#[rustfmt::skip]
const LIFT: f64 = 1.6069380442589903e60;

/// The density for `0 < x < inf`: with `z` as in [`BetaVariable`], `dz/dx = z (1 - z) / x`.
#[rustfmt::skip]
fn density(x: f64, d1: f64, d2: f64) -> f64 {
    let BetaVariable { z, rest, error } = BetaVariable::new(x, d1, d2);
    if z < SMALL {
        return density(x * LIFT, d1, d2) * LIFT.powf(1.0 - d1 / 2.0);
    }
    if rest < SMALL {
        return density(x / LIFT, d1, d2) * LIFT.powf(-1.0 - d2 / 2.0);
    }
    let slope = d1 / 2.0 * rest - d2 / 2.0 * z;
    density_by_odds(d1 / 2.0, d2 / 2.0, z, rest) * (1.0 + slope * error) / x
}

/// `I_z(d1/2, d2/2)`, the regularized incomplete beta function, and `I_(1-z)(d2/2, d1/2)` for `x > 0`.
#[rustfmt::skip]
fn standard_tails(x: f64, d1: f64, d2: f64) -> (f64, f64) {
    let BetaVariable { z, rest, error } = BetaVariable::new(x, d1, d2);
    if z < SMALL {
        let lower = standard_tails(x * LIFT, d1, d2).0 * LIFT.powf(-d1 / 2.0);
        return (lower, 1.0 - lower);
    }
    if rest < SMALL {
        let upper = standard_tails(x / LIFT, d1, d2).1 * LIFT.powf(-d2 / 2.0);
        return (1.0 - upper, upper);
    }
    let (a, b) = (d1 / 2.0, d2 / 2.0);
    let (lower, upper) = tails(a, b, z, rest);
    let change = density_by_odds(a, b, z, rest) * error;
    // Not `min`, which would turn NaN into 1.
    let bounded = |v: f64| if v > 1.0 { 1.0 } else { v };
    (bounded(lower + change), bounded(upper - change))
}
