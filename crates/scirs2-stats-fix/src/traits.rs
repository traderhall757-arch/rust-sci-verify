//! `scirs2_stats::traits` with the fix: the default quantiles, and of the three traits only the methods that the
//! copied distributions have.

use crate::error::StatsResult;
use scirs2_core::numeric::Float;

/// Moments of a distribution.
pub trait Distribution<F: Float> {
    /// The mean
    fn mean(&self) -> F;
    /// The variance
    fn var(&self) -> F;
    /// The standard deviation
    fn std(&self) -> F;
}

/// Trait for continuous distributions
#[rustfmt::skip]
pub trait ContinuousDistribution<F: Float> {
    /// The probability density at `x`
    fn pdf(&self, x: F) -> F;

    /// `P(X <= x)`
    fn cdf(&self, x: F) -> F;

    /// The probability beyond x, 1 - CDF(x), used by the default [`ppf`](Self::ppf) for q > 1/2
    ///
    /// Next to 1 the CDF has few digits of its distance from 1 left. Implementors that can compute the upper
    /// tail by itself, as for [`ContinuousCDF::sf`], should do so here: both have this default.
    fn upper_tail(&self, x: F) -> F {
        F::one() - self.cdf(x)
    }

    /// Support of the distribution (range of possible values), used by the default [`ppf`](Self::ppf)
    fn support(&self) -> (Option<F>, Option<F>) {
        (None, None) // Default: unbounded support
    }

    /// Percent point function (inverse CDF)
    ///
    /// # Arguments
    ///
    /// * `q` - Quantile (probability) in [0, 1]
    ///
    /// # Returns
    ///
    /// The value x such that CDF(x) = q
    ///
    /// The default searches for the smallest number whose CDF is at least q, by bisection down to
    /// neighbouring numbers, so its accuracy is that of the CDF, and for q > 1/2 that of
    /// [`upper_tail`](Self::upper_tail). It needs about 70 evaluations.
    /// Implementors whose distribution does not cover the whole line should give its
    /// [`support`](Self::support), which is the answer for q = 0 and q = 1. NaN gives NaN.
    fn ppf(&self, q: F) -> StatsResult<F> {
        if q.is_nan() {
            return Ok(q);
        }
        if q < F::zero() || q > F::one() {
            return Err(crate::error::StatsError::InvalidArgument(
                "Quantile must be in [0, 1]".to_string(),
            ));
        }
        let (low, high) = self.support();
        let (low, high) = (
            low.unwrap_or_else(F::neg_infinity),
            high.unwrap_or_else(F::infinity),
        );
        // A computed CDF reaches 0 and 1 before the ends of the support.
        if q == F::zero() {
            return Ok(low);
        }
        if q == F::one() {
            return Ok(high);
        }
        let beyond = F::one() - q;
        if beyond <= q {
            Ok(first_where(|x| self.upper_tail(x) <= beyond, low, high))
        } else {
            Ok(first_where(|x| self.cdf(x) >= q, low, high))
        }
    }
}

/// Trait for continuous distributions that support CDF-related functions
#[rustfmt::skip]
pub trait ContinuousCDF<F: Float>: ContinuousDistribution<F> {
    /// Survival function (1 - CDF)
    ///
    /// # Arguments
    ///
    /// * `x` - Point at which to evaluate the survival function
    ///
    /// # Returns
    ///
    /// The survival probability at x (1 - CDF(x))
    ///
    /// This default is `1 - cdf(x)` and therefore returns 0 as soon as the CDF
    /// rounds to 1. Implementors with a closed-form or regularized-function
    /// upper tail should override it (all continuous distributions in this
    /// crate do).
    fn sf(&self, x: F) -> F {
        self.upper_tail(x)
    }

    /// Inverse survival function (PPF(1 - q))
    ///
    /// # Arguments
    ///
    /// * `q` - Probability in [0, 1]
    ///
    /// # Returns
    ///
    /// The value x such that SF(x) = q (equivalent to PPF(1 - q))
    ///
    /// For q >= 1/2 the default is PPF(1 - q), and for smaller q, where `1 - q` would round, a search
    /// for the smallest number whose SF is at most q, by bisection as in the default
    /// [`ppf`](ContinuousDistribution::ppf). Distributions with a cheap direct inverse upper tail
    /// override it.
    fn isf(&self, q: F) -> StatsResult<F> {
        if q < F::zero() || q > F::one() {
            return Err(crate::error::StatsError::InvalidArgument(
                "Probability must be in [0, 1]".to_string(),
            ));
        }
        let rest = F::one() - q;
        if !(q > F::zero() && q <= rest) {
            return self.ppf(rest);
        }
        let (low, high) = self.support();
        let (low, high) = (
            low.unwrap_or_else(F::neg_infinity),
            high.unwrap_or_else(F::infinity),
        );
        Ok(first_where(|x| self.sf(x) <= q, low, high))
    }
}

/// The smallest number in `[low, high]` with `reached(x)`, for a condition that holds from some number
/// on; `high` where nothing below it is reached.
///
/// An infinite end is replaced by a bracket that doubles outwards from 2 or -2. The bracket is then
/// halved until no number lies between its ends: at 0 first, and in the logarithm while its ends are more than
/// a factor of 4 apart, so that a small quantile takes no more steps than others and gets the same relative
/// accuracy.
#[rustfmt::skip]
fn first_where<F: Float>(reached: impl Fn(F) -> bool, low: F, high: F) -> F {
    let two = F::one() + F::one();
    let (mut below, mut above) = (low, high);
    if low.is_infinite() {
        below = -two;
        while below.is_finite() && reached(below) {
            above = below;
            below = two * below;
        }
        if below.is_infinite() {
            below = F::min_value();
            if reached(below) {
                return below;
            }
        }
    } else if reached(low) {
        return low;
    }
    if above.is_infinite() {
        above = two;
        while above.is_finite() && !reached(above) {
            below = below.max(above);
            above = two * above;
        }
        if above.is_infinite() {
            above = F::max_value();
            if !reached(above) {
                return high;
            }
        }
    }
    if below <= F::zero() && above >= F::zero() {
        if reached(F::zero()) {
            above = F::zero();
        } else {
            below = F::zero();
        }
    }
    loop {
        let middle = between(below, above);
        if middle <= below || middle >= above {
            return above;
        }
        if reached(middle) {
            above = middle;
        } else {
            below = middle;
        }
    }
}

/// A number between `low` and `high`, which do not lie on two sides of 0: their geometric mean where they are
/// more than a factor of 4 apart (from the smallest number where one of them is 0), else their mean.
#[rustfmt::skip]
fn between<F: Float>(low: F, high: F) -> F {
    let two = F::one() + F::one();
    let (near, far) = (low.abs().min(high.abs()), low.abs().max(high.abs()));
    if far / two / two >= near {
        let smallest = F::min_positive_value() * F::epsilon();
        let mean = near.max(smallest).sqrt() * far.sqrt();
        if high > F::zero() {
            mean
        } else {
            -mean
        }
    } else {
        low + (high - low) / two
    }
}
