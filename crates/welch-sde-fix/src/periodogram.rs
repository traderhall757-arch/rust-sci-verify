//! `welch_sde::periodogram` with the fix.

use std::ops::Deref;

use welch_sde::{Signal, Window};

use crate::Welch;

/// The estimate at the frequencies from 0 to below half the sampling frequency; it derefs to
/// the values.
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub struct Periodogram<T: Signal>(T, Vec<T>);

#[rustfmt::skip]
impl<T: Signal> Deref for Periodogram<T> {
    type Target = [T];

    fn deref(&self) -> &Self::Target {
        self.1.as_slice()
    }
}

#[rustfmt::skip]
impl<T: Signal> Periodogram<T> {
    fn new<W: Window<T>>(welch: &Welch<T, W>, u: T) -> Self {
        let n = welch.dft_size / 2;
        Self(
            welch.fs,
            welch
                .dfts()
                .chunks(welch.dft_size)
                .map(|dft| dft.iter().take(n).map(|x| x.norm_sqr()).collect::<Vec<T>>())
                .fold(vec![T::zero(); n], |mut a, p| {
                    a.iter_mut().zip(p).for_each(|(a, p)| *a += p);
                    a
                })
                .into_iter()
                .map(|x| x * u)
                .collect(),
        )
    }

    /// The frequencies, in the units of the sampling frequency.
    pub fn frequency(&self) -> Vec<T> {
        let n = self.1.len();
        let fs = self.0;
        (0..n)
            .map(|i| {
                // the `n` frequencies are the first half of the discrete Fourier transform's
                T::from_usize(i).unwrap() * fs * T::from_f32(0.5).unwrap()
                    / T::from_usize(n).unwrap()
            })
            .collect()
    }
}

/// The estimate as a spectral density.
pub trait SpectralDensityPeriodogram<T: Signal> {
    /// The two-sided density: the mean of |X|^2 over the segments, divided by the sampling
    /// frequency and the sum of the squared window.
    fn periodogram(&self) -> Periodogram<T>;
}

/// The estimate as a power spectrum.
pub trait PowerSpectrumPeriodogram<T: Signal> {
    /// The two-sided spectrum: the mean of |X|^2 over the segments, divided by the square of
    /// the sum of the window.
    fn periodogram(&self) -> Periodogram<T>;
}

#[rustfmt::skip]
impl<'a, T: Signal, W: Window<T>> SpectralDensityPeriodogram<T> for Welch<'a, T, W> {
    fn periodogram(&self) -> Periodogram<T> {
        let u = (self.window.sqr_sum() * T::from_usize(self.n_segment).unwrap() * self.fs).recip();
        Periodogram::new(self, u)
    }
}

#[rustfmt::skip]
impl<'a, T: Signal, W: Window<T>> PowerSpectrumPeriodogram<T> for Welch<'a, T, W> {
    fn periodogram(&self) -> Periodogram<T> {
        let u = (self.window.sum_sqr() * T::from_usize(self.n_segment).unwrap()).recip();
        Periodogram::new(self, u)
    }
}
