//! The Erlang distribution's cdf, sf and density, through the patched `Gamma`
//! (findings 012, 082 and 162).

use super::Gamma;
use statrs::distribution::{Continuous, ContinuousCDF, GammaError};
use statrs::statistics::{Max, Min};

/// The Erlang distribution, as `statrs::distribution::Erlang` but on the
/// patched `Gamma`.
#[derive(Copy, Clone, PartialEq, Debug)]
#[rustfmt::skip]
pub struct Erlang {
    g: Gamma,
}

#[rustfmt::skip]
impl Erlang {
    /// An Erlang distribution with whole-number shape `shape` and rate `rate`.
    pub fn new(shape: u64, rate: f64) -> Result<Erlang, GammaError> {
        Gamma::new(shape as f64, rate).map(|g| Erlang { g })
    }
}

#[rustfmt::skip]
impl ContinuousCDF<f64, f64> for Erlang {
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
impl Min<f64> for Erlang {
    fn min(&self) -> f64 {
        self.g.min()
    }
}

#[rustfmt::skip]
impl Max<f64> for Erlang {
    fn max(&self) -> f64 {
        self.g.max()
    }
}

// Part 122 of the project (patch 0003); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// The density of the patched `Gamma`, to its accuracy.
#[rustfmt::skip]
impl Continuous<f64, f64> for Erlang {
    fn pdf(&self, x: f64) -> f64 {
        self.g.pdf(x)
    }

    fn ln_pdf(&self, x: f64) -> f64 {
        self.g.ln_pdf(x)
    }
}
