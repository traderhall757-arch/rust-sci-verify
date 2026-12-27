//! `scirs2_stats::distributions::student_t` with the fix: everything but the draws.

use crate::error::{StatsError, StatsResult};
use crate::incomplete_beta::quantile;
use crate::traits::{ContinuousCDF, ContinuousDistribution, Distribution as ScirsDist};
use scirs2_core::numeric::erf::{erfc, norm_isf};
use scirs2_core::numeric::{Float, NumCast};
use scirs2_core::random::StudentT as RandStudentT;
use std::f64::consts::{FRAC_1_PI, FRAC_2_SQRT_PI};

/// Helper to convert f64 constants to generic Float type
#[inline(always)]
#[rustfmt::skip]
fn const_f64<F: Float + NumCast>(value: f64) -> F {
    F::from(value).expect("Failed to convert constant to target float type")
}

/// The coefficients `p_n`, `n = 1, 2, ...`, of the expansion in [`upper_tail`]:
/// `p_n = -1 / (2 (2n + 1)!) + (1 / n) sum_(m=1)^(n-1) (m / 2 - n) p_(n-m) / (2m + 1)!`, `p_0 = 1`.
#[rustfmt::skip]
const TAIL_COEFFICIENTS: [f64; 8] = [
    -8.333_333_333_333_333e-2,
    6.25e-3,
    -5.042_989_417_989_418e-4,
    4.343_722_442_680_776e-5,
    -3.896_385_732_323_232_3e-6,
    3.583_335_463_450_790_8e-7,
    -3.349_747_072_060_578e-8,
    3.167_585_434_316_114_8e-9,
];

/// `Gamma(a + 1/2) / (Gamma(a) sqrt(a - 1/4))` for `a >= 15`, by its expansion in
/// `1 / (a - 1/4)^2` (DLMF 5.11.14).
#[rustfmt::skip]
fn gamma_ratio(a: f64) -> f64 {
    let s = 1.0 / ((a - 0.25) * (a - 0.25));
    1.0 + s
        * (1.0 / 64.0
            + s * (-19.0 / 8192.0
                + s * (631.0 / 524_288.0
                    + s * (-174_317.0 / 134_217_728.0 + s * (20_491_783.0 / 8_589_934_592.0)))))
}

/// `P(T > t)` for Student's t with `df > 0` degrees of freedom and `t >= 0`.
#[rustfmt::skip]
pub(crate) fn upper_tail(t: f64, df: f64) -> f64 {
    // The quotient has fewer roundings than the square of w. Where the square of t is infinite, w is
    // above 1e150, which needs no square, or the tail is 0.
    let df = df.min(NORMAL_DF);
    upper_tail_at(t / df.sqrt(), t * t / df, df)
}

/// `P(T > w sqrt(df))` for `w >= 0`, given `w` and its square: half of the regularized
/// incomplete beta function `I_x(a, 1/2)`, `a = df / 2`, `x = 1 / (1 + w^2)`.
///
/// `I_x(a, 1/2) = I_x(a + n, 1/2) + sum_(k=0)^(n-1) T_k` with positive terms
/// `T_0 = x^a sqrt(1 - x) / (a B(a, 1/2))`, `T_(k+1) = T_k x (a + k + 1/2) / (a + k + 1)`
/// (DLMF 8.17.20) raises the first parameter to 15 or more. There the expansion for large `a` of
/// DiDonato and Morris (ACM Trans. Math. Softw. 18 (1992) 360-373, section 9), with
/// `b = 1/2`, `s = a - 1/4` and `u = -s ln x`, is
///
/// `I_x(a, 1/2) = Gamma(a + 1/2) / (Gamma(a) sqrt(s)) sum_(n>=0) p_n J_n`, `p_0 = 1`,
///
/// `J_0 = erfc(sqrt(u))` and
/// `J_n = ((2n - 3/2) (2n - 1/2) J_(n-1) + (u + 2n - 1/2) sqrt(u / pi) exp(-u) (ln(x) / 2)^(2n - 2)) / (4 s^2)`.
/// Nothing cancels in any of these, so small tails keep their digits, and the cost does not grow
/// with `df`. For `x < 1/2` the sum runs on until its terms are negligible, and is all of the tail.
#[rustfmt::skip]
pub(crate) fn upper_tail_at(w: f64, square: f64, df: f64) -> f64 {
    if w == 0.0 {
        return 0.5;
    }
    if w == f64::INFINITY {
        return 0.0;
    }
    // -ln x, and sqrt(1 - x).
    let (log, root) = if w >= 1e150 {
        (2.0 * w.ln(), 1.0)
    } else {
        (square.ln_1p(), w / (1.0 + square).sqrt())
    };
    let x = (-log).exp();
    let mut a = df / 2.0;
    // Terms relative to T_0, and Gamma(a + 1/2) / Gamma(a) relative to its value at the end.
    let (mut term, mut sum, mut gamma) = (1.0, 0.0, 1.0);
    let start = a;
    // At most 15 terms bring a to 15, and 57 halvings a term below 1e-17.
    for _ in 0..100 {
        if a >= 15.0 && (x >= 0.5 || term <= 1e-17 * sum) {
            break;
        }
        sum += term;
        term *= x * (a + 0.5) / (a + 1.0);
        gamma *= a / (a + 0.5);
        a += 1.0;
    }
    let s = a - 0.25;
    let ratio = gamma_ratio(a);
    // Half of the sum of the T_k.
    let first = gamma * ratio * s.sqrt() * (0.5 * FRAC_2_SQRT_PI) * root / start;
    let near = 0.5 * first * sum * (-start * log).exp();
    if x < 0.5 {
        return near;
    }

    let u = s * log;
    let h = (u * FRAC_1_PI).sqrt() * (-u).exp();
    let tail = erfc(u.sqrt());
    let (mut j, mut power, mut series) = (tail, h, 0.0);
    for (n, p) in TAIL_COEFFICIENTS.iter().enumerate() {
        let m = 2.0 * n as f64 + 0.5;
        j = (m * (m + 1.0) * j + (u + m + 1.0) * power) / (4.0 * s * s);
        power *= 0.25 * log * log;
        series += p * j;
    }
    near + 0.5 * ratio * (tail + series)
}

/// Student's t distribution structure
#[rustfmt::skip]
#[allow(dead_code)] // `rand_distr` is for the random draws, which are not copied
pub struct StudentT<F: Float + Send + Sync> {
    /// Degrees of freedom
    pub df: F,
    /// Location parameter
    pub loc: F,
    /// Scale parameter
    pub scale: F,
    /// Random number generator for this distribution
    rand_distr: RandStudentT<f64>,
}

#[rustfmt::skip]
impl<F: Float + NumCast + Send + Sync + 'static + std::fmt::Display> StudentT<F> {
    /// Create a new Student's t distribution with given degrees of freedom, location, and scale
    ///
    /// # Arguments
    ///
    /// * `df` - Degrees of freedom (> 0)
    /// * `loc` - Location parameter (default: 0)
    /// * `scale` - Scale parameter (default: 1, must be > 0)
    ///
    /// # Returns
    ///
    /// * A new StudentT distribution instance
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

        match RandStudentT::new(df_f64) {
            Ok(rand_distr) => Ok(StudentT {
                df,
                loc,
                scale,
                rand_distr,
            }),
            Err(_) => Err(StatsError::ComputationError(
                "Failed to create Student's t distribution".to_string(),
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

        let x_f64: f64 = match NumCast::from(x_std) {
            Some(value) => value,
            None => return F::nan(),
        };
        let df_f64: f64 = match NumCast::from(self.df) {
            Some(value) => value,
            None => return F::nan(),
        };
        let scale_f64: f64 = match NumCast::from(self.scale) {
            Some(value) => value,
            None => return F::nan(),
        };

        if x_f64.is_nan() || df_f64.is_nan() {
            return F::nan();
        }

        // The density vanishes in the tails.
        if x_f64.is_infinite() {
            return F::zero();
        }

        F::from(density(x_f64, df_f64) / scale_f64).unwrap_or_else(F::nan)
    }

    /// Calculate the cumulative distribution function (CDF) at a given point
    ///
    /// Uses the regularized incomplete beta function for accuracy matching scipy.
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

        // Handle NaN
        if x_std.is_nan() {
            return F::nan();
        }

        // Handle infinities
        if x_std == F::infinity() {
            return F::one();
        }
        if x_std == F::neg_infinity() {
            return F::zero();
        }

        // For t-distribution, CDF at 0 is exactly 0.5 by symmetry
        if x_std == F::zero() {
            return const_f64::<F>(0.5);
        }

        let x_f64: f64 = NumCast::from(x_std).unwrap_or(0.0);
        let df_f64: f64 = NumCast::from(self.df).unwrap_or(1.0);

        // By symmetry both tails are upper tails.
        let tail = upper_tail(x_f64.abs(), df_f64);

        let result = if x_f64 <= 0.0 { tail } else { 1.0 - tail };

        const_f64::<F>(result)
    }

    /// Survival function `P(X > x) = 1 - CDF(x)`, evaluated directly.
    ///
    /// Computing `1 - cdf(x)` loses every digit once the CDF rounds to 1
    /// (e.g. beyond ~8 standard deviations for a normal), so the upper tail is
    /// computed from its own closed or regularized form instead.
    pub fn sf(&self, x: F) -> F {
        let (Some(t), Some(df)) = (
            <f64 as NumCast>::from((x - self.loc) / self.scale),
            <f64 as NumCast>::from(self.df),
        ) else {
            return F::nan();
        };
        // Take the tail directly for t > 0 and its complement (no cancellation:
        // it is >= 0.5) otherwise.
        let tail = upper_tail(t.abs(), df);
        let sf = if t <= 0.0 { 1.0 - tail } else { tail };
        F::from(sf).unwrap_or_else(F::nan)
    }

    /// Inverse survival function: the `x` with `sf(x) = q`.
    ///
    /// By symmetry `isf(q) = 2*loc - ppf(q)`, which keeps full precision for
    /// small `q` where `ppf(1 - q)` would round `1 - q` to 1.
    pub fn isf(&self, q: F) -> StatsResult<F> {
        let lower = <Self as ContinuousDistribution<F>>::ppf(self, q)?;
        Ok(self.loc + self.loc - lower)
    }

    /// The number with the probability `tail`, at most 1/2, beyond it, for location 0 and scale 1.
    fn standard_quantile(&self, tail: f64) -> f64 {
        let df: f64 = NumCast::from(self.df).unwrap_or(f64::NAN);
        if df == f64::INFINITY {
            return norm_isf(tail);
        }
        // |t| is beyond its quantile where z = df / (df + t^2), which has the beta distribution with df/2 and
        // 1/2, is below its own; and t^2 = df * (1 - z) / z.
        let beta = quantile(df / 2.0, 0.5, 2.0 * tail, 1.0 - 2.0 * tail);
        beta.mirrored().root_of_odds() * df.sqrt()
    }
}

/// The density of Student's t with `df > 0` degrees of freedom at `t`,
/// `Gamma(a + 1/2) / (Gamma(a) sqrt(2 a pi)) (1 + t^2 / df)^-(a + 1/2)` with `a = df / 2`.
///
/// The ratio of the gamma functions comes from [`gamma_ratio`], after raising `a` to 15 or more with
/// `Gamma(a + 1) = a Gamma(a)`, and not from the difference of two logarithms, which loses more digits
/// the larger `df` is. The exponent multiplies the rounding errors of `t^2`, `t^2 / df` and `df + 1`, so
/// they are put back.
#[rustfmt::skip]
fn density(t: f64, df: f64) -> f64 {
    let df = df.min(NORMAL_DF);
    let (mut a, mut ratio) = (0.5 * df, 1.0);
    while a < 15.0 {
        ratio *= a / (a + 0.5);
        a += 1.0;
    }
    let factor = ratio * gamma_ratio(a) * ((a - 0.25) / df).sqrt() * FRAC_1_PI.sqrt();

    let square = t * t;
    let (log, log_error) = if square < 1e300 {
        let u = square / df;
        let error = ((-u).mul_add(df, square) + t.mul_add(t, -square)) / df;
        (u.ln_1p(), error / (1.0 + u))
    } else {
        // 1 is negligible, or the density is 0.
        (2.0 * t.abs().ln() - df.ln(), 0.0)
    };
    let power = 0.5 * (df + 1.0);
    // The rounding error of df + 1 (Knuth's two-sum).
    let part = 2.0 * power - df;
    let power_error = 0.5 * ((df - (2.0 * power - part)) + (1.0 - part));
    let exponent = power * log;
    let error = power.mul_add(log, -exponent) + power * log_error + power_error * log;
    factor * (-exponent).exp() * (1.0 - error)
}

/// From here on Student's t is the normal distribution, to far more digits than a double has. Infinitely
/// many degrees of freedom are taken for this number.
#[rustfmt::skip]
const NORMAL_DF: f64 = 1e100;

#[rustfmt::skip]
impl<F: Float + NumCast + Send + Sync + 'static + std::fmt::Display> ScirsDist<F> for StudentT<F> {
    fn mean(&self) -> F {
        // Mean is 0 for df > 1, undefined for df <= 1
        if self.df <= F::one() {
            F::nan()
        } else {
            self.loc
        }
    }

    fn var(&self) -> F {
        // Variance is df/(df-2) * scale^2 for df > 2
        // Undefined for df <= 2
        if self.df <= const_f64::<F>(2.0) {
            F::nan()
        } else if self.df.is_infinite() {
            // The normal distribution
            self.scale * self.scale
        } else {
            self.df / (self.df - const_f64::<F>(2.0)) * self.scale * self.scale
        }
    }

    fn std(&self) -> F {
        // Standard deviation is sqrt(var)
        self.var().sqrt()
    }
}

#[rustfmt::skip]
impl<F: Float + NumCast + Send + Sync + 'static + std::fmt::Display> ContinuousDistribution<F>
    for StudentT<F>
{
    fn pdf(&self, x: F) -> F {
        // Call the implementation from the struct
        StudentT::pdf(self, x)
    }

    fn cdf(&self, x: F) -> F {
        // Call the implementation from the struct
        StudentT::cdf(self, x)
    }

    fn ppf(&self, p: F) -> StatsResult<F> {
        // Inverse CDF using the inverse regularized incomplete beta function
        if p < F::zero() || p > F::one() {
            return Err(StatsError::DomainError(
                "Probability must be between 0 and 1".to_string(),
            ));
        }

        // Special cases
        if p == F::zero() {
            return Ok(F::neg_infinity());
        }
        if p == F::one() {
            return Ok(F::infinity());
        }
        if p == const_f64::<F>(0.5) {
            return Ok(self.loc); // t-distribution is symmetric around loc
        }

        // Only the smaller tail is needed; the distribution is symmetric.
        let p_f64: f64 = NumCast::from(p).unwrap_or(f64::NAN);
        let t_value = self.standard_quantile(p_f64.min(1.0 - p_f64));
        let signed_t = if p_f64 >= 0.5 { t_value } else { -t_value };

        Ok(F::from(signed_t).unwrap_or_else(F::nan) * self.scale + self.loc)
    }
}

#[rustfmt::skip]
impl<F: Float + NumCast + Send + Sync + 'static + std::fmt::Display> ContinuousCDF<F>
    for StudentT<F>
{
    /// Direct upper tail (see the inherent `sf`), not `1 - cdf`.
    fn sf(&self, x: F) -> F {
        StudentT::sf(self, x)
    }

    /// Tail-accurate inverse survival function (see the inherent `isf`).
    fn isf(&self, q: F) -> StatsResult<F> {
        StudentT::isf(self, q)
    }
}
