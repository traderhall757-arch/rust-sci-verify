use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::numeric::Complex64;
use scirs2_signal::detrend::detrend;
use scirs2_signal::error::SignalResult;
use scirs2_signal::filter::iir::{cheby1_bandpass_bandstop, cheby2_bandpass_bandstop};
use scirs2_signal::filter::{
    FilterCoefficients, FilterType, butter_bandpass_bandstop, cheby1, cheby2, find_poles_zeros,
    firwin, frequency_response, lfilter, tf_to_zpk,
};
use scirs2_signal::hilbert::hilbert;
use scirs2_signal::resampling::{ResamplingConfig, WindowType, resample_poly};
use scirs2_signal::savgol_filter;
use scirs2_signal::window::{get_window, kaiser};

use crate::expected;

/// The dataset's window codes, in the order of its header
/// (`reference/rsv_reference/functions.py`, `_WINDOWS`).
pub(crate) const WINDOWS: [&str; 18] = [
    "barthann",
    "bartlett",
    "blackman",
    "blackmanharris",
    "bohman",
    "boxcar",
    "cosine",
    "exponential",
    "flattop",
    "gaussian",
    "hamming",
    "hann",
    "kaiser",
    "lanczos",
    "nuttall",
    "parzen",
    "triang",
    "tukey",
];

/// The beta of the dataset's Kaiser windows.
pub(crate) const KAISER_BETA: f64 = 8.6;

/// A point of `get_window`: the window's name, its length and whether it is
/// periodic.
pub(crate) fn window_inputs(p: &Point) -> (&'static str, usize, bool) {
    // The inputs are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (code, m) = (p.scalar("window") as usize, p.scalar("m") as usize);
    (WINDOWS[code], m, p.scalar("periodic") > 0.5)
}

/// The points of `get_window` for the window `name`.
pub(crate) fn window_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "get_window").expect("get_window");
    data.points.retain(|p| window_inputs(p).0 == name);
    assert_eq!(data.points.len(), 27, "{name}");
    data
}

/// A result with one output, as the harness takes it.
pub(crate) fn outcome<E: ToString>(result: Result<Vec<f64>, E>) -> Outcome {
    match result {
        Ok(w) => Outcome::Value(vec![w]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.signal.get_window(name, M, fftbins=periodic)` on the crate's
/// `get_window(name, M, periodic)`. The dataset's parameters for kaiser,
/// gaussian, tukey and exponential are the ones the crate fixes.
fn window(p: &Point) -> Outcome {
    let (name, m, periodic) = window_inputs(p);
    outcome(get_window(name, m, periodic))
}

/// `scipy.signal.hilbert(x)` on the crate's `hilbert(x)`: the analytic
/// signal, returned as real and imaginary parts in turn (the dataset's
/// complex output).
fn analytic_signal(p: &Point) -> Outcome {
    match hilbert(&p.inputs["x"]) {
        Ok(z) => Outcome::Value(vec![z.iter().flat_map(|c| [c.re, c.im]).collect()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.signal.detrend(x, type)` on the crate's `detrend(x, Some(type))`,
/// with the dataset's type codes 0 "constant" and 1 "linear".
fn detrended(p: &Point) -> Outcome {
    let kind = if p.scalar("type") > 0.5 {
        "linear"
    } else {
        "constant"
    };
    match detrend(&p.inputs["x"], Some(kind)) {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The band type codes of the filter design datasets (`_BTYPES`).
pub(crate) const BAND_TYPES: [FilterType; 4] = [
    FilterType::Lowpass,
    FilterType::Highpass,
    FilterType::Bandpass,
    FilterType::Bandstop,
];

/// A filter design's result, b and a, on a function of the order and the band type; the
/// other inputs differ between the datasets.
pub(crate) fn design(
    p: &Point,
    function: impl Fn(usize, FilterType) -> SignalResult<FilterCoefficients>,
) -> Outcome {
    // The order and the code are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (n, code) = (p.scalar("n") as usize, p.scalar("btype") as usize);
    match function(n, BAND_TYPES[code]) {
        Ok((b, a)) => Outcome::Value(vec![b, a]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The digital band filters of `butter`, the ones `butter_bandpass_bandstop` designs.
pub(crate) fn butter_bands() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "butter").expect("butter");
    data.points
        .retain(|p| p.scalar("btype") > 1.5 && p.scalar("analog") < 0.5);
    assert_eq!(data.points.len(), 32);
    data
}

/// The points of `cheby1` with one edge (lowpass and highpass) or with two.
pub(crate) fn cheby1_points(edges: usize) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "cheby1").expect("cheby1");
    data.points.retain(|p| p.inputs["wn"].len() == edges);
    assert_eq!(data.points.len(), 24);
    data
}

/// The dataset's firwin window codes (`_FIR_WINDOWS`).
const FIR_WINDOWS: [&str; 4] = ["boxcar", "hamming", "hann", "blackman"];

/// `scipy.signal.firwin(numtaps, cutoff, window, pass_zero)` on a function with the arguments
/// of the crate's `filter::firwin`, which are the same.
pub(crate) fn fir_window_design(
    p: &Point,
    firwin: fn(usize, f64, &str, bool) -> SignalResult<Vec<f64>>,
) -> Outcome {
    // Small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (numtaps, window) = (p.scalar("numtaps") as usize, p.scalar("window") as usize);
    let pass_zero = p.scalar("pass_zero") > 0.5;
    match firwin(numtaps, p.scalar("cutoff"), FIR_WINDOWS[window], pass_zero) {
        Ok(h) => Outcome::Value(vec![h]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// Real and imaginary parts in turn, the datasets' complex outputs.
pub(crate) fn parts(z: &[Complex64]) -> Vec<f64> {
    z.iter().flat_map(|c| [c.re, c.im]).collect()
}

/// `scipy.signal.tf2zpk(b, a)` on a function with the arguments and results of the crate's
/// `filter::tf_to_zpk(b, a)`: zeros and poles (compared as sets), and the gain.
pub(crate) fn zeros_poles_gain(
    p: &Point,
    function: impl Fn(&[f64], &[f64]) -> SignalResult<(Vec<Complex64>, Vec<Complex64>, f64)>,
) -> Outcome {
    match function(&p.inputs["b"], &p.inputs["a"]) {
        Ok((z, poles, k)) => Outcome::Value(vec![parts(&z), parts(&poles), vec![k]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The gain of `tf2zpk`, for functions that return only zeros and poles.
pub(crate) fn with_gain(
    b: &[f64],
    a: &[f64],
    (zeros, poles): (Vec<Complex64>, Vec<Complex64>),
) -> (Vec<Complex64>, Vec<Complex64>, f64) {
    (zeros, poles, b[0] / a[0])
}

/// `scipy.signal.freqz(b, a, worN=f, fs=2)` on a function with the arguments of the crate's
/// `filter::frequency_response(b, a, f)`, whose frequencies are also in units
/// of the Nyquist frequency and which returns the magnitude and the phase:
/// the response is rebuilt as magnitude e^(j phase), real and imaginary parts
/// in turn.
#[allow(clippy::type_complexity)]
pub(crate) fn response(
    p: &Point,
    frequency_response: fn(&[f64], &[f64], &[f64]) -> SignalResult<(Vec<f64>, Vec<f64>)>,
) -> Outcome {
    match frequency_response(&p.inputs["b"], &p.inputs["a"], &p.inputs["f"]) {
        Ok((mag, phase)) => Outcome::Value(vec![
            mag.iter()
                .zip(&phase)
                .flat_map(|(m, ph)| [m * ph.cos(), m * ph.sin()])
                .collect(),
        ]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.signal.lfilter(b, a, x)` on the crate's `filter::lfilter(b, a, x)`.
fn linear_filter(p: &Point) -> Outcome {
    match lfilter(&p.inputs["b"], &p.inputs["a"], &p.inputs["x"]) {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The dataset's mode codes, in the order of
/// `reference/rsv_reference/functions.py` (`_SG_MODES`).
const SG_MODES: [&str; 5] = ["interp", "mirror", "constant", "nearest", "wrap"];

/// `scipy.signal.savgol_filter(x, window_length, polyorder, deriv, delta,
/// mode, cval)` on a function with the crate's `savgol_filter`'s arguments, every
/// option given.
#[allow(clippy::type_complexity)]
pub(crate) fn savitzky_golay(
    p: &Point,
    filter: fn(
        &[f64],
        usize,
        usize,
        Option<usize>,
        Option<f64>,
        Option<&str>,
        Option<f64>,
    ) -> SignalResult<Vec<f64>>,
) -> Outcome {
    // The window, order, derivative and mode code are small whole numbers
    // (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (window, order, deriv, mode) = (
        p.scalar("window") as usize,
        p.scalar("polyorder") as usize,
        p.scalar("deriv") as usize,
        p.scalar("mode") as usize,
    );
    outcome(filter(
        &p.inputs["x"],
        window,
        order,
        Some(deriv),
        Some(p.scalar("delta")),
        Some(SG_MODES[mode]),
        Some(p.scalar("cval")),
    ))
}

/// Greatest common divisor, to reduce up/down as both libraries do.
fn gcd(a: usize, b: usize) -> usize {
    if b == 0 { a } else { gcd(b, a % b) }
}

/// SciPy's default filter for `resample_poly`, as the crate's configuration: cutoff
/// 1/max(up, down) of Nyquist (`cutoff` 1.0, which the crate divides by the larger
/// factor), a Kaiser window with beta 5.0, and 2·10·max + 1 taps. The crate makes
/// 2·half·up + 1 taps, so `half` is 10·max/up after reducing up/down, a whole number
/// at every dataset pair.
pub(crate) fn scipy_filter(up: usize, down: usize) -> ResamplingConfig {
    let g = gcd(up, down);
    let (pu, qd) = (up / g, down / g);
    ResamplingConfig {
        cutoff: 1.0,
        window: WindowType::Kaiser { beta: 5.0 },
        filter_half_length: Some(10 * pu.max(qd) / pu),
        ..ResamplingConfig::default()
    }
}

/// `scipy.signal.resample_poly(x, up, down)` on a function with the arguments of the
/// crate's `resampling::resample_poly(x, up, down, config)`.
#[allow(clippy::type_complexity)]
pub(crate) fn polyphase_resample(
    p: &Point,
    resample: fn(&[f64], usize, usize, Option<&ResamplingConfig>) -> SignalResult<Vec<f64>>,
) -> Outcome {
    // The factors are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (up, down) = (p.scalar("up") as usize, p.scalar("down") as usize);
    let config = scipy_filter(up, down);
    outcome(resample(&p.inputs["x"], up, down, Some(&config)))
}

#[test]
fn scirs2_signal_matches_reference() {
    let results = [
        Check {
            function: "scirs2_signal::window::get_window",
            dataset: "get_window",
            expected: &[Expected {
                finding: "092-scirs2-signal-get-window",
                points: expected::GET_WINDOW,
            }],
        }
        .run(window),
        Check {
            function: "scirs2_signal::window::kaiser",
            dataset: "get_window",
            expected: &[Expected {
                finding: "247-scirs2-signal-window-kaiser",
                points: expected::KAISER,
            }],
        }
        .run_on(window_points("kaiser"), |p| {
            let (_, m, periodic) = window_inputs(p);
            outcome(kaiser(m, KAISER_BETA, !periodic))
        }),
        Check {
            function: "scirs2_signal::hilbert::hilbert",
            dataset: "hilbert",
            expected: &[Expected {
                finding: "091-scirs2-signal-hilbert",
                points: expected::HILBERT,
            }],
        }
        .run(analytic_signal),
        Check {
            function: "scirs2_signal::detrend::detrend",
            dataset: "detrend",
            expected: &[],
        }
        .run(detrended),
        Check {
            function: "scirs2_signal::filter::cheby2",
            dataset: "cheby2",
            expected: &[Expected {
                finding: "123-scirs2-signal-cheby2",
                points: expected::CHEBY2,
            }],
        }
        .run(|p| design(p, |n, t| cheby2(n, p.scalar("rs"), p.scalar("wn"), t))),
        Check {
            function: "scirs2_signal::filter::iir::cheby2_bandpass_bandstop",
            dataset: "cheby2_band",
            expected: &[Expected {
                finding: "123-scirs2-signal-cheby2",
                points: expected::CHEBY2_BAND,
            }],
        }
        .run(|p| {
            let (rs, wn) = (p.scalar("rs"), &p.inputs["wn"]);
            design(p, |n, t| cheby2_bandpass_bandstop(n, rs, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal::filter::cheby1",
            dataset: "cheby1",
            expected: &[Expected {
                finding: "250-scirs2-signal-cheby1",
                points: expected::CHEBY1,
            }],
        }
        .run_on(cheby1_points(1), |p| {
            design(p, |n, t| cheby1(n, p.scalar("rp"), p.inputs["wn"][0], t))
        }),
        Check {
            function: "scirs2_signal::filter::iir::cheby1_bandpass_bandstop",
            dataset: "cheby1",
            expected: &[Expected {
                finding: "250-scirs2-signal-cheby1",
                points: expected::CHEBY1_BAND,
            }],
        }
        .run_on(cheby1_points(2), |p| {
            let (rp, wn) = (p.scalar("rp"), &p.inputs["wn"]);
            design(p, |n, t| cheby1_bandpass_bandstop(n, rp, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal::filter::butter_bandpass_bandstop",
            dataset: "butter",
            expected: &[Expected {
                finding: "251-scirs2-signal-butter-bands",
                points: expected::BUTTER_BAND,
            }],
        }
        .run_on(butter_bands(), |p| {
            let wn = &p.inputs["wn"];
            design(p, |n, t| butter_bandpass_bandstop(n, wn[0], wn[1], t))
        }),
        Check {
            function: "scirs2_signal::filter::firwin",
            dataset: "firwin",
            expected: &[Expected {
                finding: "124-scirs2-signal-firwin",
                points: expected::FIRWIN,
            }],
        }
        .run(|p| fir_window_design(p, firwin)),
        Check {
            function: "scirs2_signal::filter::tf_to_zpk",
            dataset: "tf2zpk",
            expected: &[Expected {
                finding: "125-scirs2-signal-tf-to-zpk",
                points: expected::TF2ZPK,
            }],
        }
        .run(|p| zeros_poles_gain(p, tf_to_zpk)),
        Check {
            function: "scirs2_signal::filter::find_poles_zeros",
            dataset: "tf2zpk",
            expected: &[Expected {
                finding: "249-scirs2-signal-find-polynomial-roots",
                points: expected::TF2ZPK,
            }],
        }
        .run(|p| zeros_poles_gain(p, |b, a| Ok(with_gain(b, a, find_poles_zeros(b, a)?)))),
        Check {
            function: "scirs2_signal::filter::frequency_response",
            dataset: "freqz",
            expected: &[Expected {
                finding: "114-scirs2-signal-frequency-response",
                points: expected::FREQZ,
            }],
        }
        .run(|p| response(p, frequency_response)),
        Check {
            function: "scirs2_signal::filter::lfilter",
            dataset: "lfilter",
            expected: &[],
        }
        .run(linear_filter),
        Check {
            function: "scirs2_signal::savgol_filter",
            dataset: "savgol_filter",
            expected: &[Expected {
                finding: "099-scirs2-signal-savgol-filter",
                points: expected::SAVGOL_FILTER,
            }],
        }
        .run(|p| savitzky_golay(p, savgol_filter)),
        Check {
            function: "scirs2_signal::resampling::resample_poly",
            dataset: "resample_poly",
            expected: &[Expected {
                finding: "146-scirs2-signal-resample-poly-phase",
                points: expected::RESAMPLE_POLY,
            }],
        }
        .run(|p| polyphase_resample(p, resample_poly)),
    ];
    finish("scirs2-signal", &results);
}
