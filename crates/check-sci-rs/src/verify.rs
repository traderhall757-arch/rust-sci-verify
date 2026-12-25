use std::time::Duration;

use harness::{Check, Expected, Outcome, Point, finish};
use sci_rs::signal::filter::design::{
    DigitalFilter, FilterBandType, FilterOutputType, FilterType, Sos, butter_dyn, iirfilter_dyn,
};
use sci_rs::signal::filter::{lfilter_zi_dyn, sosfilt_dyn, sosfiltfilt_dyn};
use sci_rs::signal::resample::resample;
use sci_rs::stats::zscore;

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
pub(crate) fn design(p: &Point) -> (usize, Vec<f64>, FilterBandType, bool) {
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

/// The dataset's `sos` input (6 coefficients per section, row by row) as the
/// crate's sections, each from a zero state.
pub(crate) fn sections(p: &Point) -> Vec<Sos<f64>> {
    p.inputs["sos"]
        .chunks(6)
        .map(|c| Sos::new([c[0], c[1], c[2]], [c[3], c[4], c[5]]))
        .collect()
}

/// `scipy.signal.lfilter_zi(b, a)` on the crate's `lfilter_zi_dyn(b, a)`
/// (the dataset's b and a have equal lengths, as the crate requires).
fn lfilter_zi(p: &Point) -> Outcome {
    Outcome::Value(vec![lfilter_zi_dyn(&p.inputs["b"], &p.inputs["a"])])
}

/// `scipy.signal.sosfilt(sos, x)` on the crate's `sosfilt_dyn`.
fn sosfilt(p: &Point) -> Outcome {
    let mut sos = sections(p);
    Outcome::Value(vec![sosfilt_dyn(p.inputs["x"].iter(), &mut sos)])
}

/// `scipy.signal.sosfiltfilt(sos, x)` on the crate's `sosfiltfilt_dyn`.
fn sosfiltfilt(p: &Point) -> Outcome {
    Outcome::Value(vec![sosfiltfilt_dyn(p.inputs["x"].iter(), &sections(p))])
}

/// `scipy.signal.resample(x, num)` on the crate's FFT-based
/// `signal::resample::resample(x, num)`.
fn fourier_resample(p: &Point) -> Outcome {
    // The output length is a small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let num = p.scalar("num") as usize;
    Outcome::Value(vec![resample(&p.inputs["x"], num)])
}

/// `scipy.stats.zscore` of `x` repeated `repeats` times: the scores of the
/// first period, as in the dataset.
fn standard_scores(p: &Point) -> Outcome {
    let sample = repeated(p);
    first_period(p, zscore(sample.iter()).collect())
}

/// The sample of a `zscore` point: `x` repeated `repeats` times.
pub(crate) fn repeated(p: &Point) -> Vec<f64> {
    // A whole number of at most 1e5 (the generator's grid).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    p.inputs["x"].repeat(p.scalar("repeats") as usize)
}

/// The scores of the first `x` of [`repeated`], from the scores of all.
pub(crate) fn first_period(p: &Point, mut z: Vec<f64>) -> Outcome {
    assert_eq!(z.len(), repeated(p).len(), "one score per value");
    z.truncate(p.inputs["x"].len());
    Outcome::Value(vec![z])
}

/// Per point, for the checks run in child processes: none of these calls
/// takes more than milliseconds.
const TIME_LIMIT: Duration = Duration::from_secs(20);

#[test]
fn sci_rs_matches_reference() {
    // First, in child processes: lfilter_zi_dyn writes out of bounds in a
    // release build for a length-1 filter (finding 126); in a test build it
    // panics first, but a child process keeps either from ending the run.
    let isolated = Check {
        function: "sci_rs::signal::filter::lfilter_zi_dyn",
        dataset: "lfilter_zi",
        expected: &[Expected {
            finding: "126-sci-rs-lfilter-zi-length-one",
            points: expected::LFILTER_ZI,
        }],
    }
    .run_isolated("verify::sci_rs_matches_reference", TIME_LIMIT, lfilter_zi);
    let results = [
        isolated,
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
        Check {
            function: "sci_rs::signal::filter::sosfilt_dyn",
            dataset: "sosfilt",
            expected: &[],
        }
        .run(sosfilt),
        Check {
            function: "sci_rs::signal::filter::sosfiltfilt_dyn",
            dataset: "sosfiltfilt",
            expected: &[Expected {
                finding: "144-sci-rs-sosfiltfilt-short-signal",
                points: expected::SOSFILTFILT,
            }],
        }
        .run(sosfiltfilt),
        Check {
            function: "sci_rs::signal::resample::resample",
            dataset: "resample",
            expected: &[Expected {
                finding: "145-sci-rs-resample-bins",
                points: expected::RESAMPLE,
            }],
        }
        .run(fourier_resample),
        Check {
            function: "sci_rs::stats::zscore",
            dataset: "zscore",
            expected: &[
                Expected {
                    finding: "106-sci-rs-zscore",
                    points: expected::ZSCORE_SIZE,
                },
                Expected {
                    finding: "106-sci-rs-zscore",
                    points: expected::ZSCORE_LONG,
                },
                Expected {
                    finding: "106-sci-rs-zscore",
                    points: expected::ZSCORE_CONSTANT,
                },
            ],
        }
        .run(standard_scores),
        Check {
            function: "sci_rs::stats::zscore",
            dataset: "zscore_offset",
            expected: &[Expected {
                finding: "106-sci-rs-zscore",
                points: expected::ZSCORE_OFFSET,
            }],
        }
        .run(standard_scores),
    ];
    finish("sci-rs", &results);
}
