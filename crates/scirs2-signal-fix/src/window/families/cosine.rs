//! `scirs2_signal::window::families::cosine` with the fix; the windows the
//! patch does not change are the release's.

use std::f64::consts::PI;

use super::super::{_extend, _len_guards, _truncate};
use scirs2_signal::error::SignalResult;

pub use scirs2_signal::window::families::cosine::{
    blackman, blackmanharris, flattop, hamming, hann,
};

/// Nuttall's minimum four-term cosine sum (`scipy.signal.windows.nuttall`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn nuttall(m: usize, sym: bool) -> SignalResult<Vec<f64>> {
    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    // Nuttall coefficients for minimum maximum sidelobe
    let a0 = 0.3635819;
    let a1 = 0.4891775;
    let a2 = 0.1365995;
    let a3 = 0.0106411;

    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        let angle = 2.0 * PI * i as f64 / (n - 1) as f64;
        let w_val = a0 - a1 * angle.cos() + a2 * (2.0 * angle).cos() - a3 * (3.0 * angle).cos();
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}

/// Half a period of a cosine (`scipy.signal.windows.cosine`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn cosine(m: usize, sym: bool) -> SignalResult<Vec<f64>> {
    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        let w_val = (PI * (i as f64 + 0.5) / n as f64).sin();
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}

/// The modified Bartlett-Hann window (`scipy.signal.windows.barthann`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn barthann(m: usize, sym: bool) -> SignalResult<Vec<f64>> {
    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        // Distance from the center, 0 to 1/2
        let distance = (i as f64 / (n - 1) as f64 - 0.5).abs();
        let w_val = 0.62 - 0.48 * distance + 0.38 * (2.0 * PI * distance).cos();
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}
