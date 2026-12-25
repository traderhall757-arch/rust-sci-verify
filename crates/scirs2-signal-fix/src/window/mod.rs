//! `scirs2_signal::window` with the fix.

use scirs2_signal::error::{SignalError, SignalResult};

pub mod families {
    //! The window functions by family, as `scirs2_signal::window::families`.

    pub mod cosine;
    pub mod exponential;
    pub mod triangular;

    pub use scirs2_signal::window::families::{rectangular, specialized};
}

mod kaiser;

pub use kaiser::{kaiser, kaiser_bessel_derived};

/// Whether a window of `m` points is all ones (0 or 1 point).
#[rustfmt::skip]
pub(crate) fn _len_guards(m: usize) -> bool {
    // Return true for trivial windows with length 0 or 1
    m <= 1
}

/// The length of the symmetric window that a window of `m` points is made
/// from, and whether its last sample is dropped.
#[rustfmt::skip]
pub(crate) fn _extend(m: usize, sym: bool) -> (usize, bool) {
    if !sym {
        (m + 1, true)
    } else {
        (m, false)
    }
}

/// `w` without its last sample if `needed`.
#[rustfmt::skip]
pub(crate) fn _truncate(w: Vec<f64>, needed: bool) -> Vec<f64> {
    if needed {
        w[..w.len() - 1].to_vec()
    } else {
        w
    }
}

/// The window named `window_type` of `length` points, as
/// `scipy.signal.get_window(name, length, fftbins=periodic)`.
///
/// Within 1e-15 of the reference on `get_window` (18 names), relative to
/// max(|value|, scale), and for "kaiser_bessel_derived" on its points of the dataset of that
/// name. The other names, "welch", "poisson" and "dpss" (or "slepian"), are not in the dataset
/// and are the release's.
///
/// # Errors
///
/// If `length` is 0 or the name is unknown, and for a periodic window or an odd length of
/// "kaiser_bessel_derived".
#[rustfmt::skip]
pub fn get_window(window_type: &str, length: usize, periodic: bool) -> SignalResult<Vec<f64>> {
    if length == 0 {
        return Err(SignalError::ValueError(
            "Window length must be positive".to_string(),
        ));
    }

    let symmetric = !periodic;

    // Dispatch to specific window function using new modular structure
    match window_type.to_lowercase().as_str() {
        // Cosine family windows
        "hamming" => families::cosine::hamming(length, symmetric),
        "hanning" | "hann" => families::cosine::hann(length, symmetric),
        "blackman" => families::cosine::blackman(length, symmetric),
        "blackmanharris" => families::cosine::blackmanharris(length, symmetric),
        "nuttall" => families::cosine::nuttall(length, symmetric),
        "flattop" => families::cosine::flattop(length, symmetric),
        "cosine" => families::cosine::cosine(length, symmetric),
        "barthann" => families::cosine::barthann(length, symmetric),

        // Triangular family windows
        "bartlett" => families::triangular::bartlett(length, symmetric),
        "triang" => families::triangular::triang(length, symmetric),
        "parzen" => families::triangular::parzen(length, symmetric),
        "welch" => families::triangular::welch(length, symmetric),

        // Rectangular family windows
        "boxcar" | "rectangular" => families::rectangular::boxcar(length, symmetric),

        // Exponential family windows
        "kaiser" => {
            // Default beta value of 8.6 gives sidelobe attenuation of about 60dB
            families::exponential::kaiser(length, 8.6, symmetric)
        }
        "gaussian" => {
            // Default std of 1.0
            families::exponential::gaussian(length, 1.0, symmetric)
        }
        "tukey" => {
            // Default alpha of 0.5
            families::exponential::tukey(length, 0.5, symmetric)
        }
        "exponential" => {
            // Default tau of 2.0
            families::exponential::exponential(length, 2.0, symmetric)
        }
        "lanczos" => families::exponential::sinc_window(length, symmetric),

        // Specialized windows
        "bohman" => families::specialized::bohman(length, symmetric),
        "poisson" => {
            // Default alpha of 1.0
            families::specialized::poisson(length, 1.0, symmetric)
        }
        "dpss" | "slepian" => {
            // Default NW parameter of 3.0 for multitaper
            families::specialized::dpss_approximation(length, 3.0, symmetric)
        }
        "kaiser_bessel_derived" => {
            // Default beta value of 8.6
            crate::window::kaiser::kaiser_bessel_derived(length, 8.6, symmetric)
        }

        _ => Err(SignalError::ValueError(format!(
            "Unknown window type: {}. Available types: hamming, hann, blackman, bartlett, flattop, boxcar, triang, bohman, parzen, nuttall, blackmanharris, cosine, exponential, tukey, barthann, kaiser, gaussian, lanczos, poisson, dpss, kaiser_bessel_derived",
            window_type
        ))),
    }
}

/// [`get_window`] with the window's parameters, as
/// `scipy.signal.get_window((name, *parameters), length, not symmetric)`.
///
/// Without parameters the same values as [`get_window`]; tukey and kaiser
/// with others are within 1e-14 of SciPy (finding 092, "Fix"). With a parameter,
/// "lanczos" is the Lanczos interpolation kernel, not a SciPy window.
///
/// # Errors
///
/// As [`get_window`], or if a parameter is out of its range.
#[rustfmt::skip]
pub fn get_window_with_params(
    window_type: &str,
    length: usize,
    parameters: &[f64],
    symmetric: bool,
) -> SignalResult<Vec<f64>> {
    if length == 0 {
        return Err(SignalError::ValueError(
            "Window length must be positive".to_string(),
        ));
    }

    match window_type.to_lowercase().as_str() {
        // Parameterized windows
        "kaiser" => {
            let beta = parameters.first().copied().unwrap_or(8.6);
            families::exponential::kaiser(length, beta, symmetric)
        }
        "gaussian" => {
            let std = parameters.first().copied().unwrap_or(1.0);
            families::exponential::gaussian(length, std, symmetric)
        }
        "tukey" => {
            let alpha = parameters.first().copied().unwrap_or(0.5);
            families::exponential::tukey(length, alpha, symmetric)
        }
        "exponential" => {
            let tau = parameters.first().copied().unwrap_or(2.0);
            families::exponential::exponential(length, tau, symmetric)
        }
        "poisson" => {
            let alpha = parameters.first().copied().unwrap_or(1.0);
            families::specialized::poisson(length, alpha, symmetric)
        }
        "dpss" | "slepian" => {
            let nw = parameters.first().copied().unwrap_or(3.0);
            families::specialized::dpss_approximation(length, nw, symmetric)
        }
        // With a number of lobes the Lanczos kernel, without one the window
        "lanczos" => match parameters.first() {
            Some(&a) => families::exponential::lanczos(length, a, symmetric),
            None => families::exponential::sinc_window(length, symmetric),
        },
        "triangular_general" => {
            let slope_factor = parameters.first().copied().unwrap_or(1.0);
            let zero_endpoints = parameters.get(1).copied().unwrap_or(0.0) > 0.5;
            families::triangular::generalized_triangular(
                length,
                slope_factor,
                zero_endpoints,
                symmetric,
            )
        }
        "exponential_general" => {
            let decay_left = parameters.first().copied().unwrap_or(2.0);
            let decay_right = parameters.get(1).copied().unwrap_or(2.0);
            let peak_position = parameters.get(2).copied().unwrap_or(0.5);
            families::exponential::generalized_exponential(
                length,
                decay_left,
                decay_right,
                peak_position,
                symmetric,
            )
        }

        // Fall back to standard windows without parameters
        _ => get_window(window_type, length, !symmetric),
    }
}
