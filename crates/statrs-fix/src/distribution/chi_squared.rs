//! The chi-squared distribution's cdf, sf and density, through the patched `Gamma`
//! (findings 012, 082 and 162).

use super::Gamma;
use statrs::distribution::{Continuous, ContinuousCDF, GammaError};
use statrs::statistics::{Max, Min};

/// The chi-squared distribution, as `statrs::distribution::ChiSquared` but on
/// the patched `Gamma`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct ChiSquared {
    freedom: f64,
    g: Gamma,
}

#[rustfmt::skip]
impl ChiSquared {
    /// A chi-squared distribution with `freedom` degrees of freedom, the
    /// gamma distribution with shape `freedom / 2` and rate 1/2.
    pub fn new(freedom: f64) -> Result<ChiSquared, GammaError> {
        Gamma::new(freedom / 2.0, 0.5).map(|g| ChiSquared { freedom, g })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for ChiSquared {
    fn cdf(&self, x: f64) -> f64 {
        self.g.cdf(x)
    }

    fn sf(&self, x: f64) -> f64 {
        self.g.sf(x)
    }

    fn inverse_cdf(&self, p: f64) -> f64 {
        self.g.inverse_cdf(p)
    }
}

#[rustfmt::skip]
impl Min<f64> for ChiSquared {
    fn min(&self) -> f64 {
        0.0
    }
}

#[rustfmt::skip]
impl Max<f64> for ChiSquared {
    fn max(&self) -> f64 {
        f64::INFINITY
    }
}

// Part 122 of the project (patch 0003); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// The density of the patched `Gamma`, to its accuracy.
#[rustfmt::skip]
impl Continuous<f64, f64> for ChiSquared {
    fn pdf(&self, x: f64) -> f64 {
        self.g.pdf(x)
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        self.g.ln_pdf(x)
    }
}
