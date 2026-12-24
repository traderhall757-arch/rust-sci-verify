//! `butter_dyn`, which calls the fixed `iirfilter_dyn`.

use core::iter::Sum;

use nalgebra::RealField;
use num_traits::Float;

use super::{DigitalFilter, FilterBandType, FilterOutputType, FilterType, iirfilter_dyn};

/// Butterworth filter design (`scipy.signal.butter`); lowpass and the b, a
/// output unless given.
///
/// Within 1e-15 of the reference on `butter`, relative to
/// max(|value|, scale).
///
/// # Panics
///
/// As [`iirfilter_dyn`].
#[rustfmt::skip]
pub fn butter_dyn<F>(
    order: usize,
    wn: Vec<F>,
    btype: Option<FilterBandType>,
    analog: Option<bool>,
    output: Option<FilterOutputType>,
    fs: Option<F>,
) -> DigitalFilter<F>
where
    F: RealField + Float + Sum,
{
    let btype = btype.unwrap_or(FilterBandType::Lowpass);
    let analog = analog.unwrap_or(false);
    let output = output.unwrap_or(FilterOutputType::Ba);
    iirfilter_dyn::<F>(
        order,
        wn,
        None,
        None,
        Some(btype),
        Some(FilterType::Butterworth),
        Some(analog),
        Some(output),
        fs,
    )
}
