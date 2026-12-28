//! `scirs2_signal::filter::parallel::specialized`'s minimum-phase filter, with the fix.

use scirs2_signal::error::SignalResult;

use crate::filter::application::minimum_phase;

/// The same as [`minimum_phase`]. The chunk size is not used.
///
/// Within 2e-15 of the reference on `minimum_phase`, relative to max(|value|, scale).
///
/// # Errors
///
/// As [`minimum_phase`].
#[rustfmt::skip]
pub fn parallel_minimum_phase(
    b: &[f64],
    discrete_time: bool,
    _chunk_size: Option<usize>,
) -> SignalResult<Vec<f64>> {
    minimum_phase(b, discrete_time)
}
