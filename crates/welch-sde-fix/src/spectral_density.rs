//! `welch_sde::spectral_density`, unchanged but for the lifetime that its `builder` names.

use std::{fmt::Display, ops::Deref};

use welch_sde::{Build, Hann, Signal};

use crate::{Builder, Periodogram, SpectralDensityPeriodogram, Welch};

type WelchHann<'a, T> = Welch<'a, T, Hann<T>>;

/// The spectral density of a signal, with a symmetric Hann window.
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub struct SpectralDensity<'a, T: Signal>(WelchHann<'a, T>);

#[rustfmt::skip]
impl<'a, T: Signal> SpectralDensity<'a, T> {
    /// The settings of an estimate that samples `signal` at the frequency `fs`.
    pub fn builder(signal: &[T], fs: T) -> Builder<'_, T> {
        Builder::new(signal).sampling_frequency(fs)
    }

    /// The estimate.
    pub fn periodogram(&self) -> Periodogram<T> {
        <WelchHann<'a, T> as SpectralDensityPeriodogram<T>>::periodogram(&self.0)
    }
}

#[rustfmt::skip]
impl<'a, T: Signal> Build<T, Hann<T>, SpectralDensity<'a, T>> for Builder<'a, T> {
    fn build(&self) -> SpectralDensity<'a, T> {
        SpectralDensity(self.build())
    }
}

#[rustfmt::skip]
impl<'a, T: Signal> Deref for SpectralDensity<'a, T> {
    type Target = WelchHann<'a, T>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

#[rustfmt::skip]
impl<'a, T: Signal> Display for SpectralDensity<'a, T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}
