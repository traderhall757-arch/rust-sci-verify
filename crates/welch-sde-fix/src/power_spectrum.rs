//! `welch_sde::power_spectrum`, unchanged but for the lifetime that its `builder` names.

use std::{fmt::Display, ops::Deref};

use welch_sde::{Build, One, Signal};

use crate::{Builder, Periodogram, PowerSpectrumPeriodogram, Welch};

type WelchOne<'a, T> = Welch<'a, T, One<T>>;

/// The power spectrum of a signal, without a window.
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub struct PowerSpectrum<'a, T: Signal>(WelchOne<'a, T>);

#[rustfmt::skip]
impl<'a, T: Signal> PowerSpectrum<'a, T> {
    /// The settings of an estimate for `signal`.
    pub fn builder(signal: &[T]) -> Builder<'_, T> {
        Builder::new(signal)
    }

    /// The estimate.
    pub fn periodogram(&self) -> Periodogram<T> {
        <WelchOne<'a, T> as PowerSpectrumPeriodogram<T>>::periodogram(&self.0)
    }
}

#[rustfmt::skip]
impl<'a, T: Signal> Build<T, One<T>, PowerSpectrum<'a, T>> for Builder<'a, T> {
    fn build(&self) -> PowerSpectrum<'a, T> {
        PowerSpectrum(self.build())
    }
}

#[rustfmt::skip]
impl<'a, T: Signal> Deref for PowerSpectrum<'a, T> {
    type Target = WelchOne<'a, T>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

#[rustfmt::skip]
impl<'a, T: Signal> Display for PowerSpectrum<'a, T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}
