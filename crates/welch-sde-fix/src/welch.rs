//! `welch_sde::welch` with the fix.

use std::fmt::Display;

use num_complex::Complex;
use num_traits::Zero;
use rustfft::{Fft, FftDirection, algorithm::Radix4};
use welch_sde::{Build, Signal, Window};

use crate::Builder;

/// Welch's estimator: the mean of the periodograms of overlapping segments.
#[derive(Debug, Clone)]
#[rustfmt::skip]
pub struct Welch<'a, T: Signal, W: Window<T>> {
    /// number of segments (`k`)
    pub n_segment: usize,
    /// size of each segment (`l`)
    pub segment_size: usize,
    /// size of the discrete Fourier transform (`p`)
    pub dft_size: usize,
    /// overlaps starting points
    overlap_idx: usize,
    /// the signal to estimate the spectral density for
    signal: &'a [T],
    /// the signal sampling frequency `[Hz]`
    pub fs: T,
    /// segments windowing function
    pub window: W,
}

#[rustfmt::skip]
impl<'a, T: Signal, W: Window<T>> Display for Welch<'a, T, W> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Welch spectral density estimator:")?;
        writeln!(f, " - number of segment: {:>6}", self.n_segment)?;
        writeln!(f, " - segment size     : {:>6}", self.segment_size)?;
        writeln!(
            f,
            " - overlap size     : {:>6}",
            self.segment_size - self.overlap_idx
        )?;
        write!(f, " - dft size         : {:>6}", self.dft_size)
    }
}

#[rustfmt::skip]
impl<'a, T: Signal, W: Window<T>> Build<T, W, Welch<'a, T, W>> for Builder<'a, T> {
    fn build(&self) -> Welch<'a, T, W> {
        let mut l = self.segment_size;
        let mut m = l.next_power_of_two();
        if m > self.dft_max_size {
            l = self.dft_max_size;
            m = l;
        }
        // an overlap close to 1 can round to the whole segment
        let d = (l - (l as f64 * self.overlap).round() as usize).max(1);
        Welch {
            // The rounded sizes can fit another number of segments than the builder was asked for.
            n_segment: (self.signal.len() - l) / d + 1,
            segment_size: l,
            dft_size: m,
            overlap_idx: d,
            signal: self.signal,
            fs: self.fs.unwrap_or_else(T::one),
            window: W::new(l),
        }
    }
}

#[rustfmt::skip]
impl<'a, T: Signal, W: Window<T>> Welch<'a, T, W> {
    /// The settings of an estimate for `signal`.
    pub fn builder(signal: &'a [T]) -> Builder<'a, T> {
        Builder::new(signal)
    }

    // The segments, windowed and padded with zeros to the size of the transform
    fn windowed_segments(&self) -> Vec<Complex<T>> {
        let n = self.segment_size;
        let d = self.overlap_idx;
        let m = self.dft_size;
        self.signal
            .windows(n)
            .step_by(d)
            .flat_map(|s| {
                let mut buffer: Vec<Complex<T>> = vec![Complex::zero(); m];
                s.iter()
                    .zip(self.window.weights())
                    .map(|(&x, &w)| x * w)
                    .zip(&mut buffer)
                    .for_each(|(v, c)| {
                        c.re = v;
                    });
                buffer
            })
            .collect()
    }

    // Their transforms
    pub(crate) fn dfts(&self) -> Vec<Complex<T>> {
        let mut buffer = self.windowed_segments();
        let fft = Radix4::new(self.dft_size, FftDirection::Forward);
        fft.process(&mut buffer);
        buffer
    }
}
