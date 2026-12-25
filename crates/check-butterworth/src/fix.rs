//! The fix in `fixes/butterworth/` (`butterworth_fix`) on the same data as butterworth,
//! and against butterworth itself where the fix must not change anything.

use butterworth as release;
use butterworth_fix::error::FilterError;
use butterworth_fix::filter::{Cutoff, Filter};
use harness::{Check, Dataset, Outcome, Point, finish, workspace_root};

/// The filter `scipy.signal.butter(n, Wn, btype)`, as `filter` in `verify.rs`.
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

/// `scipy.signal.lfilter`, as `forward` in `verify.rs`: a 0 in front of x makes the
/// crate's start, the steady state scaled by the first sample, a start from rest.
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

/// The dataset's padding, a small whole number (checked by the generator).
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn padlen(p: &Point) -> usize {
    p.scalar("padlen") as usize
}

/// `scipy.signal.filtfilt` through `f`.
fn both_ways(p: &Point, f: impl Fn(&Filter) -> Result<Vec<f64>, FilterError>) -> Outcome {
    match filter(p).and_then(|filter| f(&filter).map_err(|e| e.to_string())) {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(e),
    }
}

/// The points of `filtfilt` with the crate's own padding, 3 times the order of the filter (twice
/// the design's for a band).
fn default_padding() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "filtfilt").expect("filtfilt");
    data.points.retain(|p| {
        let order = if p.scalar("btype") < 1.5 { 1.0 } else { 2.0 } * p.scalar("n");
        (p.scalar("padlen") - 3.0 * order).abs() < 0.5
    });
    assert_eq!(data.points.len(), 33);
    data
}

/// The digital designs of the dataset `butter` (the crate has no analog ones).
fn digital_designs() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "butter").expect("butter");
    data.points.retain(|p| p.scalar("analog") < 0.5);
    assert_eq!(data.points.len(), 88);
    data
}

/// The coefficients b and a of a filter, which it only shows in its `Debug` text
/// (`{:?}` prints a double so that it reads back as the same double).
fn coefficients(filter: &impl std::fmt::Debug) -> [Vec<f64>; 2] {
    let text = format!("{filter:?}");
    ["numerator: [", "denominator: ["].map(|name| {
        let (_, rest) = text.split_once(name).expect("the coefficients");
        let (list, _) = rest.split_once(']').expect("the end of the list");
        let number = |v: &str| v.parse().expect("a number");
        list.split(", ").map(number).collect()
    })
}

/// Every point passes, the two signals not longer than their padding as errors. The bounds are the
/// verified accuracy documented in `butterworth_fix` (worst errors 4.2e-16, 4.9e-17, 3.7e-17 and
/// 3.6e-17, rounded up); the tolerance is 1e-13.
#[test]
fn butterworth_fix_matches_reference() {
    let results = [
        Check {
            function: "butterworth_fix::filter::Filter::new",
            dataset: "butter",
            expected: &[],
        }
        .run_on(digital_designs(), |p| match filter(p) {
            Ok(f) => Outcome::Value(coefficients(&f).to_vec()),
            Err(e) => Outcome::Error(e),
        }),
        Check {
            function: "butterworth_fix::filter::Filter::forward",
            dataset: "lfilter_butter",
            expected: &[],
        }
        .run(forward),
        Check {
            function: "butterworth_fix::filter::Filter::bidirectional_with_padding",
            dataset: "filtfilt",
            expected: &[],
        }
        .run(|p| {
            both_ways(p, |f| {
                f.bidirectional_with_padding(&p.inputs["x"], padlen(p))
            })
        }),
        Check {
            function: "butterworth_fix::filter::Filter::bidirectional",
            dataset: "filtfilt",
            expected: &[],
        }
        .run_on(default_padding(), |p| {
            both_ways(p, |f| f.bidirectional(&p.inputs["x"]))
        }),
    ];
    finish("butterworth-fix", &results);
    for (result, bound) in results.iter().zip([1e-15, 2e-16, 2e-16, 2e-16]) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{}: worst error {worst:e} > {bound:e}",
            result.check.function
        );
    }
}

/// The cutoffs of `types` for the release and for the fix, in units of the sample rate `fs`.
fn cutoffs(fs: f64, low: f64, high: f64) -> [(release::Cutoff, Cutoff); 4] {
    let (low, high) = (low * fs, high * fs);
    [
        (release::Cutoff::LowPass(low), Cutoff::LowPass(low)),
        (release::Cutoff::HighPass(low), Cutoff::HighPass(low)),
        (
            release::Cutoff::BandPass(low, high),
            Cutoff::BandPass(low, high),
        ),
        (
            release::Cutoff::BandStop(low, high),
            Cutoff::BandStop(low, high),
        ),
    ]
}

/// The designs of the release, bit for bit, but for the sign of b for highpass and bandstop
/// filters of even order. Filtering both ways hides that sign, so its output is the release's for
/// every design, and so is `forward`'s but for the sign.
#[test]
fn only_the_sign_of_even_orders_changes() {
    let x: Vec<f64> = (0..60).map(|i| f64::from(i * i % 17) - 7.5).collect();
    let bits = |v: &[f64]| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    let mut changed = 0;
    for order in 1..=8 {
        for (kind, (old, new)) in cutoffs(48_000.0, 0.11, 0.32).into_iter().enumerate() {
            let old = release::Filter::new(order, 48_000.0, old).expect("a filter");
            let new = Filter::new(order, 48_000.0, new).expect("a filter");
            let ([b, a], [mut c, d]) = (coefficients(&old), coefficients(&new));
            let (y, mut z) = (old.forward(&x), new.forward(&x));
            if order % 2 == 0 && kind % 2 == 1 {
                changed += 1;
                for v in c.iter_mut().chain(&mut z) {
                    *v = -*v;
                }
            }
            assert_eq!(
                [bits(&a), bits(&b), bits(&y)],
                [bits(&d), bits(&c), bits(&z)]
            );
            let (y, z) = (old.bidirectional(&x), new.bidirectional(&x));
            assert_eq!(
                bits(&y.expect("long enough")),
                bits(&z.expect("long enough"))
            );
        }
    }
    assert_eq!(changed, 8);
}

/// The fix refuses the designs that the release refuses, with the same message.
#[test]
fn refused_designs_are_those_of_the_release() {
    let mut refused = 0;
    for (fs, low, high) in [
        (0.0, 0.1, 0.2),
        (-1.0, 0.1, 0.2),
        (2.0, 0.0, 0.2),
        (2.0, -0.1, 0.2),
        (2.0, 0.5, 0.2),
        (2.0, 0.2, 0.5),
        (2.0, 0.2, 0.0),
        (2.0, 0.2, 0.7),
        (2.0, 0.49, 0.01),
    ] {
        for (old, new) in cutoffs(fs, low, high) {
            let old = release::Filter::new(2, fs, old).map(|f| coefficients(&f).len());
            let new = Filter::new(2, fs, new).map(|f| coefficients(&f).len());
            refused += usize::from(new.is_err());
            assert_eq!(
                old.map_err(|e| e.to_string()),
                new.map_err(|e| e.to_string())
            );
        }
    }
    assert_eq!(refused, 26);
}

/// Data not longer than the padding are an error, which gives both lengths, for data of every
/// length up to the padding; the release panics at the padding's own. And no data give no output.
#[test]
fn short_data_are_an_error() {
    let f = Filter::new(1, 2.0, Cutoff::BandPass(0.2, 0.5)).expect("a filter");
    let old = release::Filter::new(1, 2.0, release::Cutoff::BandPass(0.2, 0.5)).expect("a filter");
    for n in 0..=6 {
        let error = f.bidirectional(&vec![1.0; n]).expect_err("too short");
        assert!(
            error.to_string().contains(&format!(
                "Data length {n} must be larger than the padding length 6."
            )),
            "{error}"
        );
        let release = std::panic::catch_unwind(|| old.bidirectional(&vec![1.0; n]));
        assert_eq!(release.is_err(), n == 6);
    }
    assert!(f.bidirectional(&vec![1.0; 7]).is_ok());
    assert!(f.bidirectional_with_padding(&vec![], 0).is_err());
    assert!(f.forward(&vec![]).is_empty());
    assert!(std::panic::catch_unwind(|| old.forward(&vec![])).is_err());
}
