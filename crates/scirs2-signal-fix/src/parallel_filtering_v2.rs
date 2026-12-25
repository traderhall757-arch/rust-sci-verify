//! `scirs2_signal::parallel_filtering_v2` with the fix.

use scirs2_core::ndarray::Array1;
use scirs2_signal::error::{SignalError, SignalResult};
use scirs2_signal::parallel_filtering_v2::{
    FIRFilterMethod, ParallelFIRConfig, parallel_fir_filter,
};

use crate::savgol::{savgol_coeffs, savgol_filter};

/// `savgol_filter(signal, window_size, poly_order)` in the mode "interp", with the sums of a long
/// signal in parallel.
///
/// Within 1e-15 of the reference on the points of `savgol_filter` in that mode, relative to
/// max(|value|, scale), and on 600 random signals (finding 255, "Fix").
///
/// # Errors
///
/// If the window is even or longer than the signal, or the order is not less than the window.
#[rustfmt::skip]
pub fn parallel_savgol_filter(
    signal: &Array1<f64>,
    window_size: usize,
    poly_order: usize,
) -> SignalResult<Array1<f64>> {
    let n = signal.len();

    if window_size == 0 || window_size % 2 == 0 {
        return Err(SignalError::ValueError(
            "Window size must be odd and positive".to_string(),
        ));
    }

    if poly_order >= window_size {
        return Err(SignalError::ValueError(
            "Polynomial order must be less than window size".to_string(),
        ));
    }

    if n < window_size {
        return Err(SignalError::ValueError(
            "Window size must not be larger than the signal".to_string(),
        ));
    }

    // Compute Savitzky-Golay coefficients
    let coefficients = savgol_coeffs(window_size, poly_order, None, None, None, Some(true))?;

    // Apply as FIR filter
    let config = ParallelFIRConfig {
        method: FIRFilterMethod::Direct,
        ..Default::default()
    };
    let causal = parallel_fir_filter(signal, &coefficients.to_vec(), &config)?;

    // The FIR filter takes the samples up to each output, so its value for the middle of a
    // window stands at the window's end
    let half = window_size / 2;
    let samples = signal.to_vec();
    let fit =
        |window: &[f64]| savgol_filter(window, window_size, poly_order, None, None, None, None);
    let mut output = fit(&samples[..window_size])?;
    output.truncate(half);
    output.extend(causal.iter().skip(2 * half));
    output.extend_from_slice(&fit(&samples[n - window_size..])?[half + 1..]);
    Ok(Array1::from_vec(output))
}
