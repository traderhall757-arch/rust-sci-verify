//! `scirs2_signal::window::kaiser` with the fix.

use scirs2_signal::error::SignalResult;

pub use scirs2_signal::window::kaiser_bessel_derived;

/// The Kaiser window (`scipy.signal.windows.kaiser`), for either sign of
/// `beta`.
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn kaiser(m: usize, beta: f64, sym: bool) -> SignalResult<Vec<f64>> {
    // I0 is even, so the sign of beta makes no difference
    super::families::exponential::kaiser(m, beta.abs(), sym)
}
