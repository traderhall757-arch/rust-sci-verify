//! `scirs2_signal::filter::iir::butterworth` with the fix.

use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::filter::{FilterCoefficients, FilterType, butterworth_poles, validate_order};

use super::design_from_prototype;

/// A Butterworth bandpass or bandstop filter: `scipy.signal.butter(order, [low_freq, high_freq],
/// btype)`.
///
/// Within 1e-15 of the reference on the digital band filters of `butter`, relative to
/// max(|value|, scale), and on 400 random designs of orders 1 to 6 (finding 251, "Fix").
///
/// # Errors
///
/// If the order is 0, the edges are not increasing between 0 and 1, or the type is another.
#[rustfmt::skip]
pub fn butter_bandpass_bandstop(
    order: usize,
    low_freq: f64,
    high_freq: f64,
    filter_type: FilterType,
) -> SignalResult<FilterCoefficients> {
    validate_order(order)?;

    // Validate frequency bounds
    if low_freq <= 0.0 || high_freq >= 1.0 || low_freq >= high_freq {
        return Err(SignalError::ValueError(
            "Invalid band frequencies: low must be positive, high must be less than 1, and low < high".to_string(),
        ));
    }

    if !matches!(filter_type, FilterType::Bandpass | FilterType::Bandstop) {
        return Err(SignalError::ValueError(
            "Filter _type must be Bandpass or Bandstop".to_string(),
        ));
    }

    // The analog Butterworth prototype has no finite zeros and the gain 1
    let poles = butterworth_poles(order);
    design_from_prototype(&[], &poles, 1.0, filter_type, [low_freq, high_freq])
}
