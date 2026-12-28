//! `scirs2_signal::window::families::exponential` with the fix; the windows
//! the patch does not change are the release's.

use std::f64::consts::PI;

use super::super::{_extend, _len_guards, _truncate};
use scirs2_signal::error::{SignalError, SignalResult};

pub use scirs2_signal::window::families::exponential::{
    exponential, gaussian, generalized_exponential, lanczos,
};

/// The Kaiser window (`scipy.signal.windows.kaiser`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// If `beta` is negative.
#[rustfmt::skip]
pub fn kaiser(m: usize, beta: f64, sym: bool) -> SignalResult<Vec<f64>> {
    if beta < 0.0 {
        return Err(SignalError::ValueError(
            "Beta parameter must be non-negative".to_string(),
        ));
    }

    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);
    let alpha = (n - 1) as f64 / 2.0;

    for i in 0..n {
        let x = (i as f64 - alpha) / alpha;
        let arg = beta * (1.0 - x * x).sqrt();
        let w_val = bessel_i0_ratio(arg, beta);
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}

/// The Tukey or tapered cosine window (`scipy.signal.windows.tukey`).
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// If `alpha` is not in 0 to 1.
#[rustfmt::skip]
pub fn tukey(m: usize, alpha: f64, sym: bool) -> SignalResult<Vec<f64>> {
    if !(0.0..=1.0).contains(&alpha) {
        return Err(SignalError::ValueError(
            "Alpha must be between 0.0 and 1.0".to_string(),
        ));
    }

    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);
    // In samples, not always a whole number
    let taper_length = alpha * (n - 1) as f64 / 2.0;

    for i in 0..n {
        // Samples to the nearer end
        let d = i.min(n - 1 - i) as f64;
        let w_val = if d < taper_length {
            // Left or right taper
            0.5 * (1.0 + (PI * d / taper_length - PI).cos())
        } else {
            // Rectangular middle section
            1.0
        };
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}

/// The Lanczos or sinc window (`scipy.signal.windows.lanczos`), new in the patch.
///
/// Within 1e-15 of the reference on its points of `get_window`, relative to
/// max(|value|, scale). `sym` false gives the periodic window.
///
/// # Errors
///
/// Never; the `Result` is the release's signature.
#[rustfmt::skip]
pub fn sinc_window(m: usize, sym: bool) -> SignalResult<Vec<f64>> {
    if _len_guards(m) {
        return Ok(vec![1.0; m]);
    }

    let (n, needs_trunc) = _extend(m, sym);

    let mut w = Vec::with_capacity(n);
    for i in 0..n {
        // Samples to the nearer end, and the distance from the center, 0 to 1
        let d = i.min(n - 1 - i);
        let x = (n - 1 - 2 * d) as f64 / (n - 1) as f64;
        let w_val = if d == 0 {
            0.0 // sinc(1) = 0
        } else if x == 0.0 {
            1.0 // sinc(0) = 1
        } else {
            (PI * x).sin() / (PI * x)
        };
        w.push(w_val);
    }

    Ok(_truncate(w, needs_trunc))
}

/// I0(x) exp(-|x|), from DLMF 10.25.2 up to 20 and DLMF 10.40.1 beyond.
#[rustfmt::skip]
pub(crate) fn bessel_i0e(x: f64) -> f64 {
    let x = x.abs();
    let mut sum = 1.0;
    let mut term = 1.0;
    if x <= 20.0 {
        for k in 1..=45 {
            let k = k as f64;
            term *= 0.25 * x * x / (k * k);
            sum += term;
        }
        sum * (-x).exp()
    } else {
        for k in 1..=25 {
            let k = k as f64;
            term *= (2.0 * k - 1.0) * (2.0 * k - 1.0) / (8.0 * k * x);
            sum += term;
        }
        sum / (2.0 * PI * x).sqrt()
    }
}

/// I0(x) / I0(beta), also where I0 overflows.
#[rustfmt::skip]
pub(crate) fn bessel_i0_ratio(x: f64, beta: f64) -> f64 {
    bessel_i0e(x) / bessel_i0e(beta) * (x.abs() - beta.abs()).exp()
}
