use harness::{Check, Expected, Outcome, Point, finish};
use scirs2_signal::detrend::detrend;
use scirs2_signal::hilbert::hilbert;
use scirs2_signal::window::get_window;

use crate::expected;

/// The dataset's window codes, in the order of its header
/// (`reference/rsv_reference/functions.py`, `_WINDOWS`).
const WINDOWS: [&str; 18] = [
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

/// `scipy.signal.get_window(name, M, fftbins=periodic)` on the crate's
/// `get_window(name, M, periodic)`. The dataset's parameters for kaiser,
/// gaussian, tukey and exponential are the ones the crate fixes.
fn window(p: &Point) -> Outcome {
    // The inputs are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (code, m) = (p.scalar("window") as usize, p.scalar("m") as usize);
    let periodic = p.scalar("periodic") > 0.5;
    match get_window(WINDOWS[code], m, periodic) {
        Ok(w) => Outcome::Value(vec![w]),
        Err(e) => Outcome::Error(e.to_string()),
    }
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
    ];
    finish("scirs2-signal", &results);
}
