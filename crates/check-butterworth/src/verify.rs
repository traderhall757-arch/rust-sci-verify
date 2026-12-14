use std::time::Duration;

use butterworth::{Cutoff, Filter};
use harness::{Check, Expected, Outcome, Point, finish};

use crate::expected;

/// Per-point limit for the isolated run (the crate panics on some points).
const TIME_LIMIT: Duration = Duration::from_secs(20);

/// The crate's filter for `scipy.signal.butter(n, Wn, btype)`. With a sample
/// rate of 2 the crate's cutoffs (in units of the sample rate's half) are
/// SciPy's Wn. Band types coded as in `reference/rsv_reference/functions.py`:
/// 0 lowpass, 1 highpass, 2 bandpass, 3 bandstop.
fn filter(p: &Point) -> Result<Filter, String> {
    // The order and band code are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (n, code) = (p.scalar("n") as usize, p.scalar("btype") as usize);
    let wn = &p.inputs["wn"];
    let cutoff = match code {
        0 => Cutoff::LowPass(wn[0]),
        1 => Cutoff::HighPass(wn[0]),
        2 => Cutoff::BandPass(wn[0], wn[1]),
        _ => Cutoff::BandStop(wn[0], wn[1]),
    };
    Filter::new(n, 2.0, cutoff).map_err(|e| e.to_string())
}

/// `scipy.signal.lfilter(*scipy.signal.butter(n, Wn, btype), x)` on the
/// crate's `Filter::forward`. The crate starts from the step steady state
/// scaled by the first sample (`lfilter_zi(b, a) x[0]`, the start `filtfilt`
/// uses), where `lfilter` starts from rest. So the adapter runs the crate on
/// x with a 0 in front and drops that first output: a state scaled by 0 is
/// rest, and from rest a 0 input gives a 0 output and leaves the state at
/// rest, so the remaining outputs are `lfilter`'s on x.
fn forward(p: &Point) -> Outcome {
    match filter(p) {
        Ok(f) => {
            let mut x = vec![0.0];
            x.extend_from_slice(&p.inputs["x"]);
            Outcome::Value(vec![f.forward(&x)[1..].to_vec()])
        }
        Err(e) => Outcome::Error(e),
    }
}

/// `scipy.signal.filtfilt(b, a, x, padlen=padlen)` with
/// `b, a = scipy.signal.butter(n, Wn, btype)` on the crate's
/// `Filter::bidirectional_with_padding(x, padlen)`: both extend the signal by
/// its odd reflection over padlen samples and start each pass from the step
/// steady state scaled by the pass's first sample.
fn bidirectional(p: &Point) -> Outcome {
    // padlen is a small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let padlen = p.scalar("padlen") as usize;
    match filter(p).and_then(|f| {
        f.bidirectional_with_padding(&p.inputs["x"], padlen)
            .map_err(|e| e.to_string())
    }) {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e),
    }
}

#[test]
fn butterworth_matches_reference() {
    let results = [
        Check {
            function: "butterworth::Filter::bidirectional_with_padding",
            dataset: "filtfilt",
            expected: &[Expected {
                finding: "097-butterworth-filter",
                points: expected::FILTFILT,
            }],
        }
        .run_isolated(
            "verify::butterworth_matches_reference",
            TIME_LIMIT,
            bidirectional,
        ),
        Check {
            function: "butterworth::Filter::forward",
            dataset: "lfilter_butter",
            expected: &[Expected {
                finding: "097-butterworth-filter",
                points: expected::LFILTER_BUTTER,
            }],
        }
        .run(forward),
    ];
    finish("butterworth", &results);
}
