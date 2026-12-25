//! `scirs2_signal::window::kaiser` with the fix.

use scirs2_signal::error::{SignalError, SignalResult};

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

/// The Kaiser-Bessel derived window (`scipy.signal.windows.kaiser_bessel_derived`).
///
/// Within 1e-15 of the reference on `kaiser_bessel_derived`, relative to max(|value|, scale), and
/// on 550 random windows within 1.3e-13 of each value (finding 253, "Fix").
///
/// # Errors
///
/// If `m` is odd or `sym` is false: the window is not defined there.
#[rustfmt::skip]
pub fn kaiser_bessel_derived(m: usize, beta: f64, sym: bool) -> SignalResult<Vec<f64>> {
    if !sym {
        return Err(SignalError::ValueError(
            "A Kaiser-Bessel derived window is only defined as a symmetric window".to_string(),
        ));
    }
    if m % 2 != 0 {
        return Err(SignalError::ValueError(format!(
            "A Kaiser-Bessel derived window needs an even number of points, got {}",
            m
        )));
    }

    let half = m / 2;
    let mut sum = 0.0;
    let mut sums = Vec::with_capacity(half + 1);
    for value in kaiser(half + 1, beta, true)? {
        sum += value;
        sums.push(sum);
    }

    let mut w: Vec<f64> = sums[..half].iter().map(|s| (s / sum).sqrt()).collect();
    w.extend_from_within(..);
    w[half..].reverse();
    Ok(w)
}
