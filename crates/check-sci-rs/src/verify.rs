use harness::{Check, Expected, Outcome, Point, finish};
use sci_rs::signal::filter::design::{
    DigitalFilter, FilterBandType, FilterOutputType, FilterType, butter_dyn, iirfilter_dyn,
};

use crate::expected;

/// The dataset's band-type codes, in the order of
/// `reference/rsv_reference/functions.py` (`_BTYPES`).
const BTYPES: [FilterBandType; 4] = [
    FilterBandType::Lowpass,
    FilterBandType::Highpass,
    FilterBandType::Bandpass,
    FilterBandType::Bandstop,
];

/// The design inputs: order, critical frequencies, band type and analog.
fn design(p: &Point) -> (usize, Vec<f64>, FilterBandType, bool) {
    // The order and band code are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (n, code) = (p.scalar("n") as usize, p.scalar("btype") as usize);
    (
        n,
        p.inputs["wn"].clone(),
        BTYPES[code],
        p.scalar("analog") > 0.5,
    )
}

/// `scipy.signal.butter(N, Wn, btype, analog)` (output 'ba') on the crate's
/// `butter_dyn` with `FilterOutputType::Ba` and no sampling frequency (Wn in
/// units of the Nyquist frequency, as in SciPy).
fn butter_ba(p: &Point) -> Outcome {
    let (n, wn, btype, analog) = design(p);
    match butter_dyn::<f64>(
        n,
        wn,
        Some(btype),
        Some(analog),
        Some(FilterOutputType::Ba),
        None,
    ) {
        DigitalFilter::Ba(f) => Outcome::Value(vec![f.b, f.a]),
        _ => Outcome::Error("not a b/a filter".to_owned()),
    }
}

/// `scipy.signal.iirfilter(N, Wn, btype, analog, ftype='butter',
/// output='zpk')` on the crate's `iirfilter_dyn` with
/// `FilterType::Butterworth` and `FilterOutputType::Zpk`: zeros and poles as
/// real and imaginary parts in turn (compared as sets), and the gain.
fn iirfilter_zpk(p: &Point) -> Outcome {
    let (n, wn, btype, analog) = design(p);
    let f = iirfilter_dyn::<f64>(
        n,
        wn,
        None,
        None,
        Some(btype),
        Some(FilterType::Butterworth),
        Some(analog),
        Some(FilterOutputType::Zpk),
        None,
    );
    match f {
        DigitalFilter::Zpk(f) => Outcome::Value(vec![
            f.z.iter().flat_map(|c| [c.re, c.im]).collect(),
            f.p.iter().flat_map(|c| [c.re, c.im]).collect(),
            vec![f.k],
        ]),
        _ => Outcome::Error("not a zeros/poles/gain filter".to_owned()),
    }
}

#[test]
fn sci_rs_matches_reference() {
    let results = [
        Check {
            function: "sci_rs::signal::filter::design::butter_dyn",
            dataset: "butter",
            expected: &[Expected {
                finding: "095-sci-rs-butter-ba-length",
                points: expected::BUTTER,
            }],
        }
        .run(butter_ba),
        Check {
            function: "sci_rs::signal::filter::design::iirfilter_dyn",
            dataset: "iirfilter",
            expected: &[],
        }
        .run(iirfilter_zpk),
    ];
    finish("sci-rs", &results);
}
