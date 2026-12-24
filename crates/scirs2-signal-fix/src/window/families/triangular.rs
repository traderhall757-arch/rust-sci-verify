//! `scirs2_signal::window::families::triangular` with the fix; the windows
//! the patch does not change are the release's.

use super::super::{_extend, _len_guards, _truncate};
use scirs2_signal::error::SignalResult;

pub use scirs2_signal::window::families::triangular::{generalized_triangular, welch};

/// The triangular window that is 0 at both ends (`scipy.signal.windows.bartlett`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn bartlett(m: usize, sym: bool) -> SignalResult<Vec<f64>> {
    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        // Samples to the nearer end
        let d = i.min(n - 1 - i);
        let w_val = 2.0 * d as f64 / (n - 1) as f64;
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}

/// The triangular window that is not 0 at the ends (`scipy.signal.windows.triang`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn triang(m: usize, sym: bool) -> SignalResult<Vec<f64>> {
    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        // Samples to the nearer end
        let d = i.min(n - 1 - i);
        let w_val = if n % 2 == 0 {
            (2 * d + 1) as f64 / n as f64
        } else {
            (2 * d + 2) as f64 / (n + 1) as f64
        };
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}

/// The Parzen window (`scipy.signal.windows.parzen`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn parzen(m: usize, sym: bool) -> SignalResult<Vec<f64>> {
    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);

    for i in 0..n {
        // The distance from the center, x, and to the end, 1 - x, in units of
        // n / 2 (E. Parzen, Technometrics 3 (1961), 167-190)
        let d = i.min(n - 1 - i);
        let x = (n - 1 - 2 * d) as f64 / n as f64;
        let end = (2 * d + 1) as f64 / n as f64;

        let w_val = if x <= 0.5 {
            1.0 - 6.0 * x.powi(2) * end
        } else {
            2.0 * end.powi(3)
        };

        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}
