use harness::{Check, Expected, Outcome, Point, finish};
use scirs2_core::ndarray::ArrayView1;
use scirs2_stats::spectral_density::{Window, periodogram};

use crate::expected;

/// The dataset's window codes, in the order of its header
/// (`reference/rsv_reference/functions.py`, `_PSD_WINDOWS`): the crate's
/// windows are the symmetric ones (`2 pi t / (n - 1)`), as in the dataset,
/// and its Tukey window has alpha 0.5.
const WINDOWS: [Window; 6] = [
    Window::Rectangular,
    Window::Hann,
    Window::Hamming,
    Window::Blackman,
    Window::Bartlett,
    Window::Tukey,
];

/// `scipy.signal.periodogram(x, window=w, detrend, scaling='density')` on the
/// crate's `periodogram(x, window, detrend)`, which has fs = 1 and removes the
/// mean when `detrend` is true.
fn density(p: &Point) -> Outcome {
    // The window code is a small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let window = WINDOWS[p.scalar("window") as usize];
    let x = ArrayView1::from(p.inputs["x"].as_slice());
    match periodogram(&x, window, p.scalar("detrend") > 0.5) {
        Ok(r) => Outcome::Value(vec![r.frequencies.to_vec(), r.psd.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

#[test]
fn scirs2_stats_matches_reference() {
    let results = [Check {
        function: "scirs2_stats::spectral_density::periodogram",
        dataset: "periodogram",
        expected: &[Expected {
            finding: "128-scirs2-stats-periodogram-odd-length",
            points: expected::PERIODOGRAM,
        }],
    }
    .run(density)];
    finish("scirs2-stats", &results);
}
