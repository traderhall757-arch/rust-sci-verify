//! The fix in `fixes/sci-rs/` (`sci_rs_fix`) on the same data as the sci-rs
//! originals it replaces, and against sci-rs itself where the fix must not
//! change anything.

use std::fmt::Debug;
use std::panic::{AssertUnwindSafe, catch_unwind};

use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use sci_rs::na::{DMatrix, DVector};
use sci_rs::signal::filter::design::{
    BesselThomsonNorm, DigitalFilter, FilterBandType, FilterOutputType, FilterType, Sos,
    iirfilter_dyn as release_iirfilter,
};
use sci_rs::signal::filter::{
    lfilter_zi_dyn as release_lfilter_zi, sosfiltfilt_dyn as release_sosfiltfilt,
};
use sci_rs::signal::resample::resample as release_resample;
use sci_rs_fix::linalg::companion_dyn;
use sci_rs_fix::signal::filter::design::{butter_dyn, iirfilter_dyn};
use sci_rs_fix::signal::filter::{
    SignalTooShort, lfilter_zi_dyn, sosfiltfilt_dyn, try_sosfiltfilt_dyn,
};
use sci_rs_fix::signal::resample::resample;

use crate::expected;
use crate::verify::{design, sections};

/// `scipy.signal.butter(N, Wn, btype, analog)`, as `butter_ba` in
/// `verify.rs`.
fn butter_ba(p: &Point) -> Outcome {
    let (n, wn, btype, analog) = design(p);
    let output = Some(FilterOutputType::Ba);
    match butter_dyn::<f64>(n, wn, Some(btype), Some(analog), output, None) {
        DigitalFilter::Ba(f) => Outcome::Value(vec![f.b, f.a]),
        _ => Outcome::Error("not a b/a filter".to_owned()),
    }
}

/// `scipy.signal.iirfilter(..., output='zpk')`, as `iirfilter_zpk` in
/// `verify.rs`.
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

/// The dataset `lfilter_zi` without its two pure gains, which have no
/// companion matrix (`the_companion_matrix_needs_two_coefficients` below).
fn filters_with_a_state() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "lfilter_zi").expect("lfilter_zi");
    let all = data.points.len();
    data.points.retain(|p| p.inputs["a"].len() > 1);
    assert_eq!(all - data.points.len(), 2);
    data
}

/// `scipy.signal.lfilter_zi` by its definition: the solution of
/// zi = A^T zi + B with A the companion matrix of a and
/// B_j = b_j - a_j b_0 (b and a divided by a_0), solved with row exchanges.
fn state_from_the_companion_matrix(p: &Point) -> Outcome {
    let (b, a) = (&p.inputs["b"], &p.inputs["a"]);
    let n = a.len() - 1;
    let companion: DMatrix<f64> = companion_dyn(a.iter(), a.len());
    let rhs = DVector::from_fn(n, |j, _| (b[j + 1] - a[j + 1] / a[0] * b[0]) / a[0]);
    match (DMatrix::identity(n, n) - companion.transpose())
        .lu()
        .solve(&rhs)
    {
        Some(zi) => Outcome::Value(vec![zi.iter().copied().collect()]),
        None => Outcome::Error("singular".to_owned()),
    }
}

/// Every point passes, except the 2 signals too short for `sosfiltfilt_dyn`,
/// which the fix leaves as it is (finding 144) and which
/// `try_sosfiltfilt_dyn`, the function it adds, reports. The bounds are
/// the verified accuracy documented in `sci_rs_fix`, per check (worst errors
/// 4.2e-16, 3.8e-15, 2.2e-15, 2.2e-16, 1.7e-16 and 2.4e-17 twice, rounded up); the tolerance of all six datasets is 1e-13.
#[test]
fn sci_rs_fix_matches_reference() {
    let results = [
        Check {
            function: "sci_rs_fix::signal::filter::design::butter_dyn",
            dataset: "butter",
            expected: &[],
        }
        .run(butter_ba),
        Check {
            function: "sci_rs_fix::signal::filter::design::iirfilter_dyn",
            dataset: "iirfilter",
            expected: &[],
        }
        .run(iirfilter_zpk),
        Check {
            function: "sci_rs_fix::signal::filter::lfilter_zi_dyn",
            dataset: "lfilter_zi",
            expected: &[],
        }
        .run(|p| Outcome::Value(vec![lfilter_zi_dyn(&p.inputs["b"], &p.inputs["a"])])),
        Check {
            function: "sci_rs_fix::linalg::companion_dyn",
            dataset: "lfilter_zi",
            expected: &[],
        }
        .run_on(filters_with_a_state(), state_from_the_companion_matrix),
        Check {
            function: "sci_rs_fix::signal::resample::resample",
            dataset: "resample",
            expected: &[],
        }
        .run(|p| {
            // The output length is a small whole number (checked by the generator).
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let num = p.scalar("num") as usize;
            Outcome::Value(vec![resample(&p.inputs["x"], num)])
        }),
        Check {
            function: "sci_rs_fix::signal::filter::try_sosfiltfilt_dyn",
            dataset: "sosfiltfilt",
            expected: &[],
        }
        .run(
            |p| match try_sosfiltfilt_dyn(p.inputs["x"].iter(), &sections(p)) {
                Ok(y) => Outcome::Value(vec![y]),
                Err(e) => Outcome::Error(e.to_string()),
            },
        ),
        Check {
            function: "sci_rs_fix::signal::filter::sosfiltfilt_dyn",
            dataset: "sosfiltfilt",
            expected: &[Expected {
                finding: "144-sci-rs-sosfiltfilt-short-signal",
                points: expected::SOSFILTFILT,
            }],
        }
        .run(|p| Outcome::Value(vec![sosfiltfilt_dyn(p.inputs["x"].iter(), &sections(p))])),
    ];
    finish("sci-rs-fix", &results);
    let bounds = [1e-15, 1e-14, 5e-15, 1e-15, 5e-16, 1e-16, 1e-16];
    for (result, bound) in results.iter().zip(bounds) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{} on {}: worst error {worst:e} > {bound:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// What a call gives, as text (`{:?}` prints a double so that it reads back
/// as the same double): its value, or the message it panics with.
fn outcome<T: Debug>(f: impl FnOnce() -> T) -> Result<String, String> {
    catch_unwind(AssertUnwindSafe(f))
        .map(|v| format!("{v:?}"))
        .map_err(|e| match e.downcast::<String>() {
            Ok(message) => *message,
            Err(e) => (*e.downcast::<&str>().expect("a message")).to_owned(),
        })
}

/// The arguments of `iirfilter_dyn`. The filter type as a function that
/// makes it, because sci-rs's `FilterType` cannot be copied.
#[derive(Clone, Copy, Debug)]
struct Design {
    n: usize,
    wn: &'static [f64],
    rp: Option<f64>,
    rs: Option<f64>,
    btype: Option<FilterBandType>,
    ftype: Option<fn() -> FilterType>,
    analog: Option<bool>,
    output: Option<FilterOutputType>,
    fs: Option<f64>,
}

/// A digital lowpass filter of order 3 with every other argument left out.
const LOWPASS: Design = Design {
    n: 3,
    wn: &[0.3],
    rp: None,
    rs: None,
    btype: Some(FilterBandType::Lowpass),
    ftype: None,
    analog: None,
    output: None,
    fs: None,
};

impl Design {
    /// What the release and the fix make of it, in this order.
    fn outcomes(self) -> [Result<String, String>; 2] {
        [release_iirfilter::<f64>, iirfilter_dyn::<f64>].map(|f| {
            outcome(|| {
                f(
                    self.n,
                    self.wn.to_vec(),
                    self.rp,
                    self.rs,
                    self.btype,
                    self.ftype.map(|make| make()),
                    self.analog,
                    self.output,
                    self.fs,
                )
            })
        })
    }
}

/// Zeros, poles, gain and second-order sections come out of the fix bit for
/// bit as from the release, for every band type, with and without a
/// sampling frequency, and so does b, a where the release is right (digital
/// bandpass and every bandstop).
#[test]
fn other_designs_are_those_of_the_release() {
    use FilterBandType::{Bandpass, Bandstop, Highpass, Lowpass};
    for (btype, wn) in [
        (Lowpass, &[0.31][..]),
        (Highpass, &[0.31]),
        (Bandpass, &[0.12, 0.47]),
        (Bandstop, &[0.12, 0.47]),
    ] {
        for (analog, fs) in [(true, None), (false, None), (false, Some(1.7))] {
            let mut outputs = vec![FilterOutputType::Zpk];
            if !analog {
                outputs.push(FilterOutputType::Sos);
            }
            if btype == Bandstop || (btype == Bandpass && !analog) {
                outputs.push(FilterOutputType::Ba);
            }
            for (n, output) in (1..=7).flat_map(|n| outputs.iter().map(move |&o| (n, o))) {
                let design = Design {
                    n,
                    wn,
                    btype: Some(btype),
                    analog: Some(analog),
                    output: Some(output),
                    fs,
                    ..LOWPASS
                };
                let [release, fix] = design.outcomes();
                assert!(release.is_ok(), "{design:?}: {release:?}");
                assert_eq!(release, fix, "{design:?}");
            }
        }
    }
}

/// The fix refuses what the release refuses, with the same message.
#[test]
fn refused_designs_are_those_of_the_release() {
    use FilterBandType::{Bandpass, Bandstop, Highpass};
    let band = Design {
        wn: &[0.2, 0.4],
        btype: Some(Bandpass),
        ..LOWPASS
    };
    let kind = |make: fn() -> FilterType| Design {
        ftype: Some(make),
        ..LOWPASS
    };
    let (one, zero, below) = (Some(1.0), Some(0.0), Some(-1.0));
    let single = "single critical frequency Wn for lowpass or highpass";
    let start_and_stop = "start and stop frequencies for bandpass or bandstop";
    #[rustfmt::skip]
    let refused = [
        (Design { wn: &[0.1, 0.2, 0.3], ..band }, "Wn may be of len 1 or 2"),
        (Design { analog: Some(true), fs: one, ..LOWPASS }, "fs cannot be specified for an analog"),
        (Design { wn: &[0.0], ..LOWPASS }, "must be greater than 0"),
        (Design { wn: &[0.0], analog: Some(true), ..LOWPASS }, "must be greater than 0"),
        (Design { wn: &[-0.1, 0.4], ..band }, "must be greater than 0"),
        (Design { wn: &[0.4, 0.2], ..band }, "Wn[0] must be less than Wn[1]"),
        (Design { wn: &[0.4, 0.4], ..band }, "Wn[0] must be less than Wn[1]"),
        (Design { rp: below, ..LOWPASS }, "passband ripple (rp) must be positive"),
        (Design { rs: below, ..LOWPASS }, "stopband attenuation (rs) must be positive"),
        (Design { wn: &[1.0], ..LOWPASS }, "must be 0 < Wn < 1"),
        (Design { wn: &[0.5, 1.5], ..band }, "must be 0 < Wn < 1"),
        (Design { wn: &[2.5], fs: Some(5.0), ..LOWPASS }, "0 < Wn < fs/2 (fs=5 -> fs/2=2.5)"),
        (Design { wn: &[0.2, 0.4], ..LOWPASS }, single),
        (Design { btype: Some(Highpass), ..band }, single),
        (Design { btype: Some(Bandpass), ..LOWPASS }, start_and_stop),
        (Design { btype: Some(Bandstop), ..LOWPASS }, start_and_stop),
        (Design { btype: None, ..LOWPASS }, start_and_stop),
        (kind(|| FilterType::ChebyshevI), "(rp) must be provided to design a Chebyshev I"),
        (kind(|| FilterType::ChebyshevII), "must be provided to design an Chebyshev II"),
        (kind(|| FilterType::CauerElliptic), "Both rp and rs must be provided"),
        (Design { rp: one, ..kind(|| FilterType::CauerElliptic) }, "Both rp and rs must be provided"),
        (Design { rs: one, ..kind(|| FilterType::CauerElliptic) }, "Both rp and rs must be provided"),
        // The types that the release does not have yet.
        (Design { rp: one, ..kind(|| FilterType::ChebyshevI) }, "not yet implemented"),
        (Design { rp: one, ..kind(|| FilterType::ChebyshevII) }, "not yet implemented"),
        (Design { rp: one, rs: one, ..kind(|| FilterType::CauerElliptic) }, "not yet implemented"),
        (kind(|| FilterType::BesselThomson(BesselThomsonNorm::Phase)), "not yet implemented"),
    ];
    for (design, message) in refused {
        let [release, fix] = design.outcomes();
        let refusal = release.clone().expect_err("a refusal");
        assert!(refusal.contains(message), "{design:?}: {refusal}");
        assert_eq!(release, fix, "{design:?}");
    }
    // No ripple is no refusal, and a Butterworth filter ignores it.
    let ignored = Design {
        rp: zero,
        rs: zero,
        output: Some(FilterOutputType::Zpk),
        ..LOWPASS
    };
    let [release, fix] = ignored.outcomes();
    assert!(release.is_ok(), "{release:?}");
    assert_eq!(release, fix);
}

/// The defaults: a digital bandpass filter for `iirfilter_dyn`, a digital
/// lowpass filter for `butter_dyn`, both as b, a.
#[test]
fn defaults_are_those_of_scipy() {
    let band = [0.2, 0.4];
    let default = iirfilter_dyn::<f64>(2, band.to_vec(), None, None, None, None, None, None, None);
    let DigitalFilter::Ba(f) = default else {
        panic!("{default:?}");
    };
    assert_eq!((f.b.len(), f.a.len()), (5, 5));
    let default = butter_dyn::<f64>(2, vec![0.2], None, None, None, None);
    let DigitalFilter::Ba(f) = default else {
        panic!("{default:?}");
    };
    assert_eq!((f.b.len(), f.a.len()), (3, 3));
}

/// For filters longer than 1 the state is the release's, bit for bit, also
/// where a starts with zeros (no reference point does), and the fix refuses
/// what the release refuses.
#[test]
fn other_states_are_those_of_the_release() {
    let filters: [(&[f64], &[f64]); 7] = [
        (&[0.5, 0.5], &[1.0, -0.3]),
        (&[1.0, 2.0, 3.0], &[0.0, 2.0, 1.0]),
        (&[1.0, 2.0, 3.0, 4.0], &[0.0, 0.0, 4.0, 1.0]),
        (&[0.3, -0.2, 0.7, 0.1], &[1.7, 0.4, -0.3, 0.2]),
        (&[1.0, 2.0], &[0.0, 0.0]),
        (&[1.0], &[0.0]),
        (&[1.0, 2.0], &[1.0]),
    ];
    for (i, (b, a)) in filters.into_iter().enumerate() {
        let release = outcome(|| release_lfilter_zi(b, a));
        assert_eq!(release.is_ok(), i < 4, "{b:?} {a:?}: {release:?}");
        assert_eq!(release, outcome(|| lfilter_zi_dyn(b, a)), "{b:?} {a:?}");
    }
}

/// What the release writes outside the matrix, the fix refuses: a companion
/// matrix of fewer than 2 coefficients (SciPy raises an error), and more
/// coefficients than announced.
#[test]
fn the_companion_matrix_needs_two_coefficients() {
    let refusal = |a: &[f64], m| outcome(|| -> DMatrix<f64> { companion_dyn(a.iter(), m) });
    let fewer = Err("A companion matrix needs at least 2 coefficients".to_owned());
    assert_eq!(refusal(&[2.0], 1), fewer);
    assert_eq!(refusal(&[], 0), fewer);
    let more = refusal(&[1.0, 2.0, 3.0], 2).expect_err("a refusal");
    assert!(more.contains("out of bounds"), "{more}");
}

/// Where the release resamples right (an even length to more samples, or to
/// the same number), the fix gives the same bits; and resampling to no
/// samples still gives none.
#[test]
fn right_resamplings_are_those_of_the_release() {
    let x = [0.3, -1.7, 2.9, 0.4, -0.6, 1.1, 5.3, -2.2];
    for (len, n) in [(8, 8), (8, 9), (8, 12), (6, 11), (2, 2), (2, 7), (4, 0)] {
        let release = outcome(|| release_resample(&x[..len], n));
        assert!(release.is_ok(), "{len} to {n}: {release:?}");
        assert_eq!(release, outcome(|| resample(&x[..len], n)), "{len} to {n}");
    }
}

/// `sosfiltfilt_dyn` gives what the release gives, its panics included, and
/// `try_sosfiltfilt_dyn` the same values, but an error with both lengths
/// where the release panics. For sections of order 2 and 1, and for those
/// with only one of b_2 and a_2 equal to 0, which count as order 2; at every
/// length from none to past the padding.
#[test]
fn filtering_both_ways_is_that_of_the_release_with_an_error_for_short_signals() {
    let second = Sos::new([0.13, 0.26, 0.13], [1.0, -0.75, 0.27]);
    let first = Sos::new([0.34, 0.34, 0.0], [1.0, -0.32, 0.0]);
    let no_b2 = Sos::new([0.4, 0.2, 0.0], [1.0, -0.5, 0.2]);
    let no_a2 = Sos::new([0.4, 0.2, 0.1], [1.0, -0.5, 0.0]);
    let x: Vec<f64> = (0..20).map(|i| f64::from(i * i % 7) - 2.5).collect();
    // The padding of each filter, from scipy.signal.sosfiltfilt.
    let filters: [(&[Sos<f64>], usize); 7] = [
        (&[second], 9),
        (&[first], 6),
        (&[no_b2], 9),
        (&[no_a2], 9),
        (&[no_b2, no_a2], 12),
        (&[first, second], 12),
        (&[first, first], 9),
    ];
    for (sos, padlen) in filters {
        for len in 0..=x.len() {
            let x = &x[..len];
            let release = outcome(|| release_sosfiltfilt(x.iter(), sos));
            assert_eq!(release.is_ok(), len > padlen, "{sos:?}, {len} samples");
            assert_eq!(release, outcome(|| sosfiltfilt_dyn(x.iter(), sos)));
            match try_sosfiltfilt_dyn(x.iter(), sos) {
                Ok(y) => assert_eq!(release, Ok(format!("{y:?}"))),
                Err(e) => {
                    assert!(release.is_err(), "{sos:?}, {len} samples: {e}");
                    assert_eq!(e, SignalTooShort { len, padlen });
                }
            }
        }
    }
    let error: Box<dyn std::error::Error> = Box::new(SignalTooShort { len: 4, padlen: 9 });
    assert_eq!(
        error.to_string(),
        "the length of the signal (4) must be greater than the padding (9)"
    );
}
