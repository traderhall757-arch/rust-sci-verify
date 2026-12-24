//! `sosfiltfilt_dyn`, unchanged, and `try_sosfiltfilt_dyn`, which the fix
//! adds beside it.

use core::borrow::Borrow;
use core::cmp::min;
use core::fmt;
use core::iter::Sum;
use core::ops::SubAssign;

use nalgebra::{DVector, RealField, Scalar};
use num_traits::{One, Zero};
use sci_rs::signal::filter::design::Sos;
use sci_rs::signal::filter::{Pad, pad, sosfilt_dyn, sosfilt_zi_dyn};

/// The error of [`try_sosfiltfilt_dyn`]: the signal is not longer than the
/// samples that are added at each end.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[rustfmt::skip]
pub struct SignalTooShort {
    /// The number of samples in the signal
    pub len: usize,
    /// The number of samples added at each end; `len` must be greater
    pub padlen: usize,
}

impl fmt::Display for SignalTooShort {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "the length of the signal ({}) must be greater than the padding ({})",
            self.len, self.padlen
        )
    }
}

impl std::error::Error for SignalTooShort {}

/// The number of taps of the filter `sos` that sets the padding: 2 n + 1 for
/// n sections, one less for each of order 1.
#[rustfmt::skip]
fn sosfiltfilt_ntaps<F: RealField + Copy>(sos: &[Sos<F>]) -> usize {
    let bzeros = sos.iter().filter(|s| s.b[2] == F::zero()).count();
    let azeros = sos.iter().filter(|s| s.a[2] == F::zero()).count();
    2 * sos.len() + 1 - min(bzeros, azeros)
}

/// A filter in second-order sections applied forward and backward to the
/// signal `y` with its odd extension (`scipy.signal.sosfiltfilt`).
///
/// Within 1e-16 of the reference on `sosfiltfilt`, relative to
/// max(|value|, scale), and an error at its undefined points.
///
/// # Errors
///
/// If the signal is not longer than the padding, 3 times the taps, where
/// SciPy raises an error too.
///
/// # Panics
///
/// If every `a` of a section is 0.
#[rustfmt::skip]
pub fn try_sosfiltfilt_dyn<YI, F>(y: YI, sos: &[Sos<F>]) -> Result<Vec<F>, SignalTooShort>
where
    F: RealField + Copy + PartialEq + Scalar + Zero + One + Sum + SubAssign,
    YI: Iterator,
    YI::Item: Borrow<F>,
{
    let y = y.map(|yi| *yi.borrow()).collect::<Vec<F>>();
    let (len, padlen) = (y.len(), 3 * sosfiltfilt_ntaps(sos));
    if len <= padlen {
        return Err(SignalTooShort { len, padlen });
    }
    Ok(sosfiltfilt_dyn(y.iter(), sos))
}

/// The same filter as sci-rs has it, for the signals that are long enough.
///
/// Within 1e-16 of the reference on `sosfiltfilt`, relative to
/// max(|value|, scale), where that is defined.
///
/// # Panics
///
/// If the signal is not longer than the padding (finding 144), or every `a`
/// of a section is 0.
#[rustfmt::skip]
pub fn sosfiltfilt_dyn<YI, F>(y: YI, sos: &[Sos<F>]) -> Vec<F>
where
    F: RealField + Copy + PartialEq + Scalar + Zero + One + Sum + SubAssign,
    YI: Iterator,
    YI::Item: Borrow<F>,
{
    let ntaps = sosfiltfilt_ntaps(sos);
    let y = y.map(|yi| *yi.borrow()).collect::<Vec<F>>();
    let y_len = y.len();
    let x = DVector::<F>::from_vec(y);
    let (edge, ext) = pad(Pad::Odd, None, x, 0, ntaps);

    let mut init_sos = sos.to_vec();
    sosfilt_zi_dyn::<_, _, Sos<F>>(init_sos.iter_mut());

    let x0 = *ext.index(0);
    let mut sos_x = init_sos.clone();
    for s in sos_x.iter_mut() {
        s.zi0 *= x0;
        s.zi1 *= x0;
    }
    let y = sosfilt_dyn(ext.iter(), &mut sos_x);

    let y0 = *y.last().unwrap();
    let mut sos_y = init_sos;
    for s in sos_y.iter_mut() {
        s.zi0 *= y0;
        s.zi1 *= y0;
    }
    let mut z = sosfilt_dyn(y.iter().rev(), &mut sos_y)
        .into_iter()
        .skip(edge)
        .take(y_len)
        .collect::<Vec<_>>();
    z.reverse();
    z
}
