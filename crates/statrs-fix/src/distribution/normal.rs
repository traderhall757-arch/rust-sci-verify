//! The normal distribution's cdf and sf on the patched `erfc` (finding 009), and
//! its density, unchanged, for Student's t with infinite degrees of freedom.

use super::{ContinuousCDF, internal};
use crate::function::erf;
use core::f64::consts as f64_consts;
use statrs::consts;
use statrs::distribution::NormalError;
use statrs::statistics::{Max, Min};

/// The normal distribution, as `statrs::distribution::Normal` but with the
/// patched `erfc` in its `cdf` and `sf`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Normal {
    mean: f64,
    std_dev: f64,
}

#[rustfmt::skip]
impl Normal {
    /// A normal distribution with mean `mean` and standard deviation
    /// `std_dev`; an error if the mean is NaN or `std_dev` is not positive.
    pub fn new(mean: f64, std_dev: f64) -> Result<Normal, NormalError> {
        if mean.is_nan() {
            return Err(NormalError::MeanInvalid);
        }

        if std_dev.is_nan() || std_dev <= 0.0 {
            return Err(NormalError::StandardDeviationInvalid);
        }

        Ok(Normal { mean, std_dev })
    }

    /// The standard normal distribution (mean 0, standard deviation 1).
    pub fn standard() -> Normal {
        Normal {
            mean: 0.0,
            std_dev: 1.0,
        }
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Normal {
    fn cdf(&self, x: f64) -> f64 {
        cdf_unchecked(x, self.mean, self.std_dev)
    }

    fn sf(&self, x: f64) -> f64 {
        sf_unchecked(x, self.mean, self.std_dev)
    }

    fn ln_cdf(&self, x: f64) -> f64 {
        ln_tail((self.mean - x) / self.std_dev)
    }

    fn ln_sf(&self, x: f64) -> f64 {
        ln_tail((x - self.mean) / self.std_dev)
    }
}

#[rustfmt::skip]
impl Min<f64> for Normal {
    fn min(&self) -> f64 {
        f64::NEG_INFINITY
    }
}

#[rustfmt::skip]
impl Max<f64> for Normal {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

/// The cdf of the normal distribution with mean `mean` and standard
/// deviation `std_dev` at `x`, without checking the parameters.
#[rustfmt::skip]
pub fn cdf_unchecked(x: f64, mean: f64, std_dev: f64) -> f64 {
    0.5 * erf::erfc((mean - x) / (std_dev * f64_consts::SQRT_2))
}

/// The sf of the normal distribution with mean `mean` and standard
/// deviation `std_dev` at `x`, without checking the parameters.
#[rustfmt::skip]
pub fn sf_unchecked(x: f64, mean: f64, std_dev: f64) -> f64 {
    0.5 * erf::erfc((x - mean) / (std_dev * f64_consts::SQRT_2))
}

#[rustfmt::skip]
impl core::default::Default for Normal {
    fn default() -> Self {
        Self::standard()
    }
}

// Part 122 of the project (patch 0003); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// The density of the normal distribution with mean `mean` and standard
/// deviation `std_dev` at `x`, without checking the parameters.
#[rustfmt::skip]
pub fn pdf_unchecked(x: f64, mean: f64, std_dev: f64) -> f64 {
    let d = (x - mean) / std_dev;
    (-0.5 * d * d).exp() / (consts::SQRT_2PI * std_dev)
}

/// The logarithm of `pdf_unchecked`.
#[rustfmt::skip]
pub fn ln_pdf_unchecked(x: f64, mean: f64, std_dev: f64) -> f64 {
    let d = (x - mean) / std_dev;
    (-0.5 * d * d) - consts::LN_SQRT_2PI - std_dev.ln()
}

/// The logarithm of the probability beyond `z` standard deviations (finding 055): the
/// asymptotic expansion of `erfc` (DLMF 7.12.1) beyond 30, where `erfc` underflows soon.
#[rustfmt::skip]
fn ln_tail(z: f64) -> f64 {
    if z > 30.0 {
        let u = 1.0 / (z * z);
        let rest = -u * (1.0 - u * (3.0 - u * (15.0 - u * 105.0)));
        -0.5 * z * z - z.ln() - consts::LN_SQRT_2PI + rest.ln_1p()
    } else {
        internal::ln_of_smaller(sf_unchecked(z, 0.0, 1.0), cdf_unchecked(z, 0.0, 1.0))
    }
}
