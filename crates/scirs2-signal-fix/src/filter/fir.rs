//! `scirs2_signal::filter::fir` with the fix.

use std::fmt::Debug;

use scirs2_core::numeric::{Float, NumCast};
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::filter::validate_cutoff_frequency;

/// A lowpass (`pass_zero`) or highpass filter of `_numtaps` taps by the window method:
/// `scipy.signal.firwin(_numtaps, cutoff, window=window, pass_zero=pass_zero)` for the windows
/// hamming, hann, blackman and boxcar.
///
/// Within 1e-15 of the reference on `firwin`, relative to max(|h|, scale), and on 600 random
/// filters of up to 151 taps (finding 124, "Fix").
///
/// # Errors
///
/// If there are fewer than 3 taps, or an even number for a highpass filter; if the cutoff is not
/// between 0 and 1; if the window is another.
#[rustfmt::skip]
pub fn firwin<T>(
    _numtaps: usize,
    cutoff: T,
    window: &str,
    pass_zero: bool,
) -> SignalResult<Vec<f64>>
where
    T: Float + NumCast + Debug,
{
    if _numtaps < 3 {
        return Err(SignalError::ValueError(
            "Number of taps must be at least 3".to_string(),
        ));
    }

    if !pass_zero && _numtaps.is_multiple_of(2) {
        return Err(SignalError::ValueError(
            "A highpass filter needs an odd number of taps".to_string(),
        ));
    }

    let wc = validate_cutoff_frequency(cutoff)?;

    // Calculate the ideal impulse response
    let mid = (_numtaps - 1) as f64 / 2.0;
    let mut h = vec![0.0; _numtaps];

    for (i, item) in h.iter_mut().enumerate() {
        let n = i as f64 - mid;

        *item = if n == 0.0 {
            // The limit of the general case; the highpass filter is 1 at n = 0 minus the lowpass
            if pass_zero {
                wc
            } else {
                1.0 - wc
            }
        } else {
            // General case: sinc function
            let sinc_val = (wc * std::f64::consts::PI * n).sin() / (std::f64::consts::PI * n);
            if pass_zero {
                sinc_val
            } else {
                -sinc_val
            }
        };
    }

    // Apply window function
    let window_coeffs = generate_window(_numtaps, window)?;
    for (i, coeff) in h.iter_mut().enumerate() {
        *coeff *= window_coeffs[i];
    }

    // Normalize to ensure unity gain at DC (for lowpass) or Nyquist (for highpass), where the
    // taps have alternating signs, + in the middle
    let response: f64 = h
        .iter()
        .enumerate()
        .map(|(i, &coeff)| {
            if pass_zero || i.abs_diff(_numtaps / 2).is_multiple_of(2) {
                coeff
            } else {
                -coeff
            }
        })
        .sum();
    for coeff in &mut h {
        *coeff /= response;
    }

    Ok(h)
}

/// The four windows (the release's code).
#[rustfmt::skip]
fn generate_window(_length: usize, windowtype: &str) -> SignalResult<Vec<f64>> {
    let mut window = vec![0.0; _length];

    match windowtype.to_lowercase().as_str() {
        "hamming" => {
            for (i, w) in window.iter_mut().enumerate() {
                let n = i as f64;
                let total = _length as f64;
                *w = 0.54 - 0.46 * (2.0 * std::f64::consts::PI * n / (total - 1.0)).cos();
            }
        }
        "hann" | "hanning" => {
            for (i, w) in window.iter_mut().enumerate() {
                let n = i as f64;
                let total = _length as f64;
                *w = 0.5 * (1.0 - (2.0 * std::f64::consts::PI * n / (total - 1.0)).cos());
            }
        }
        "blackman" => {
            for (i, w) in window.iter_mut().enumerate() {
                let n = i as f64;
                let total = _length as f64;
                let arg = 2.0 * std::f64::consts::PI * n / (total - 1.0);
                *w = 0.42 - 0.5 * arg.cos() + 0.08 * (2.0 * arg).cos();
            }
        }
        "rectangular" | "boxcar" => {
            window.fill(1.0);
        }
        _ => {
            return Err(SignalError::ValueError(format!(
                "Unknown window type: {}. Supported types: hamming, hann, blackman, rectangular",
                windowtype
            )));
        }
    }

    Ok(window)
}
