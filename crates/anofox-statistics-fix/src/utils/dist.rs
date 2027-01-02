//! The distributions of the test statistics.
//!
//! [`Normal`] and [`StudentsT`] take the place of `statrs`'s types of the same names, whose tails
//! are off in statrs 0.18: the normal one by up to 1e-10 of its value from half a standard
//! deviation on, Student's t by more the more degrees of freedom there are, and the quantile of
//! the latter by up to 1e-3 from a few thousand on.
//!
//! The functions are NaN-safe wrappers. `statrs` panics when, for example,
//! `FisherSnedecor::sf` gets a NaN statistic, or `inverse_cdf` gets a
//! probability outside `[0, 1]`. A NaN statistic can come from degenerate data
//! (zero variance), so these wrappers return NaN instead of panicking.

use crate::utils::students_t;
use statrs::distribution::{self, ChiSquared, ContinuousCDF};
use statrs::distribution::{NormalError, StudentsTError};
use statrs::statistics::{Distribution, Max, Min};
use std::f64::consts::{FRAC_1_PI, FRAC_1_SQRT_2, PI, SQRT_2};

/// `exp(-t^2)` at `t = 1/4, 3/4, 5/4, ...`
const GAUSSIAN: [f64; 13] = [
    0.9394130628134758,
    0.569782824730923,
    0.2096113871510978,
    0.04677062238395898,
    0.006329715427485747,
    0.0005195746821548384,
    2.586810022265412e-05,
    7.811489408304491e-07,
    1.4307241918567688e-08,
    1.5893910094516368e-10,
    1.0709232382508077e-12,
    4.37661850287085e-15,
    1.0848552640429378e-17,
];

/// `P(Z > z)` for a standard normal `Z`; NaN for NaN.
///
/// For `z >= 0` and `x = z / sqrt(2)` this is half of
/// `erfc(x) = (x / pi) exp(-x^2) * integral over the line of exp(-t^2) / (t^2 + x^2) dt`,
/// by the midpoint rule with step `h = 1/2`, whose only error of a size that matters is the residue
/// at `t = i x`, `2 / (1 + exp(2 pi x / h))`, as long as `x < pi / h` (Chiarella and Reichel, Math.
/// Comp. 22 (1968) 137-143; Hunter and Regan, Math. Comp. 26 (1972) 539-541). The rest is about
/// `exp(-pi^2 / h^2) = 7e-18` of the value, so the tail has 15 digits at every size.
pub(crate) fn normal_tail(z: f64) -> f64 {
    if z < 0.0 {
        return 1.0 - normal_tail(-z);
    }
    if z > 40.0 {
        // Below the smallest double; the sum would be 0 times infinity for an infinite z.
        return 0.0;
    }
    let half_square = 0.5 * z * z;
    let sum: f64 = (0..13)
        .map(|i| {
            let t = 0.5 * i as f64 + 0.25;
            GAUSSIAN[i] / (t * t + half_square)
        })
        .sum();
    // exp(-z^2 / 2) without the rounding error of the square: the square of `near` is exact.
    let near = (16.0 * z).trunc() / 16.0;
    let rest = -0.5 * (z - near) * (z + near);
    let gaussian = (-0.5 * near * near).exp() * rest.exp();
    let residue = if z < 2.0 * PI * SQRT_2 {
        1.0 / (1.0 + (4.0 * PI * FRAC_1_SQRT_2 * z).exp())
    } else {
        0.0
    };
    0.5 * FRAC_1_SQRT_2 * FRAC_1_PI * z * gaussian * sum + residue
}

/// The normal distribution, with the tails of [`normal_tail`].
pub(crate) struct Normal(distribution::Normal);

impl Normal {
    /// The distribution with this mean and standard deviation; an error if one is NaN or the
    /// latter not positive.
    pub(crate) fn new(mean: f64, std_dev: f64) -> Result<Self, NormalError> {
        distribution::Normal::new(mean, std_dev).map(Normal)
    }

    /// The distribution with mean 0 and standard deviation 1.
    pub(crate) fn standard() -> Self {
        Normal(distribution::Normal::standard())
    }

    fn standardized(&self, x: f64) -> f64 {
        let mean = self.0.mean().unwrap_or(f64::NAN);
        (x - mean) / self.0.std_dev().unwrap_or(f64::NAN)
    }
}

impl Min<f64> for Normal {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

impl Max<f64> for Normal {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

impl ContinuousCDF<f64, f64> for Normal {
    fn cdf(&self, x: f64) -> f64 {
        normal_tail(-self.standardized(x))
    }

    fn sf(&self, x: f64) -> f64 {
        normal_tail(self.standardized(x))
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        self.0.inverse_cdf(p)
    }
}

/// Student's t distribution, with the tails and the quantiles of [`students_t`].
pub(crate) struct StudentsT(distribution::StudentsT);

impl StudentsT {
    /// The distribution with this location, scale and degrees of freedom; an error if one is NaN or
    /// one of the last two not positive.
    pub(crate) fn new(location: f64, scale: f64, freedom: f64) -> Result<Self, StudentsTError> {
        distribution::StudentsT::new(location, scale, freedom).map(StudentsT)
    }

    fn standardized(&self, x: f64) -> f64 {
        (x - self.0.location()) / self.0.scale()
    }
}

impl Min<f64> for StudentsT {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

impl Max<f64> for StudentsT {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

impl ContinuousCDF<f64, f64> for StudentsT {
    fn cdf(&self, x: f64) -> f64 {
        students_t::tail(-self.standardized(x), self.0.freedom())
    }

    fn sf(&self, x: f64) -> f64 {
        students_t::tail(self.standardized(x), self.0.freedom())
    }

    /// The quantile; NaN for `p` outside [0, 1].
    fn inverse_cdf(&self, p: f64) -> f64 {
        self.0.location() + self.0.scale() * students_t::quantile(p, self.0.freedom())
    }
}

/// `dist.inverse_cdf(p)`, or NaN for p outside [0, 1].
pub(crate) fn inv_or_nan<D: ContinuousCDF<f64, f64>>(dist: &D, p: f64) -> f64 {
    if (0.0..=1.0).contains(&p) {
        dist.inverse_cdf(p)
    } else {
        f64::NAN
    }
}

/// Chi-squared survival function; NaN for a NaN statistic or invalid df.
pub(crate) fn chisq_sf(x: f64, df: f64) -> f64 {
    if df == 1.0 {
        // The square of a standard normal variable; statrs gives 1 for x below 1e-15.
        return 2.0 * normal_tail(x.sqrt());
    }
    match ChiSquared::new(df) {
        Ok(d) if !x.is_nan() => d.sf(x),
        _ => f64::NAN,
    }
}
