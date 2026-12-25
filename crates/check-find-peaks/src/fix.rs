//! The fix in `fixes/find_peaks/` (`find_peaks_fix`) on the same data as find_peaks,
//! and against find_peaks itself where the fix must not change anything.

use std::fmt::Debug;
use std::panic::{AssertUnwindSafe, catch_unwind};

use find_peaks_fix::{Peak, PeakFinder};
use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};

use crate::expected;
use crate::verify::option;

/// The peaks' positions and, if wanted, prominences, from left to right, as the
/// dataset has them.
fn outcome(mut peaks: Vec<Peak<f64>>, prominences: bool) -> Outcome {
    peaks.sort_by_key(Peak::middle_position);
    #[allow(clippy::cast_precision_loss)]
    let mut out = vec![peaks.iter().map(|q| q.middle_position() as f64).collect()];
    if prominences {
        let prominence = |q: &Peak<f64>| q.prominence.expect("a prominence");
        out.push(peaks.iter().map(prominence).collect());
    }
    Outcome::Value(out)
}

/// The dataset's distance (SciPy's `distance`) as a whole number of samples: SciPy keeps
/// peaks at least ceil(distance) samples apart.
fn distance(p: &Point) -> Option<usize> {
    // The grid's distances are small positive whole or half numbers.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    option(p, "distance").map(|d| d.ceil() as usize)
}

/// The dataset's height and prominence limits on `finder`; the prominence is always
/// limited, because the crate only gives it then.
fn limit<S>(finder: &mut PeakFinder<f64, S>, p: &Point)
where
    S: Clone + std::ops::Sub<Output = S> + PartialOrd,
{
    if let Some(h) = option(p, "height") {
        finder.with_min_height(h);
    }
    finder.with_min_prominence(option(p, "prominence").unwrap_or(0.0));
}

/// `scipy.signal.find_peaks`, its `threshold` as `with_min_threshold`.
fn find_peaks(p: &Point) -> Outcome {
    let mut finder = PeakFinder::new(&p.inputs["x"]);
    limit(&mut finder, p);
    if let Some(t) = option(p, "threshold") {
        finder.with_min_threshold(t);
    }
    if let Some(d) = distance(p) {
        finder.with_min_distance(d);
    }
    outcome(finder.find_peaks(), true)
}

/// The same with the samples half a unit apart, and an upper limit of the threshold that no value reaches.
fn find_peaks_with_x(p: &Point) -> Outcome {
    let y = &p.inputs["x"];
    #[allow(clippy::cast_precision_loss)]
    let x: Vec<f64> = (0..y.len()).map(|i| 0.5 * i as f64).collect();
    let mut finder = PeakFinder::new_with_x(y, &x);
    limit(&mut finder, p);
    finder.with_max_threshold(f64::MAX);
    if let Some(t) = option(p, "threshold") {
        finder.with_min_threshold(t);
    }
    #[allow(clippy::cast_precision_loss)]
    if let Some(d) = distance(p) {
        finder.with_min_distance(0.5 * d as f64);
    }
    outcome(finder.find_peaks(), true)
}

/// The points of the dataset `find_peaks` that set the option `name` (as many as `count`).
fn points_with(name: &str, count: usize) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "find_peaks").expect("find_peaks");
    data.points.retain(|p| option(p, name).is_some());
    assert_eq!(data.points.len(), count, "{name}");
    data
}

/// The points of the dataset `find_peaks` without limits.
fn points_without_limits() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "find_peaks").expect("find_peaks");
    let names = ["height", "threshold", "distance", "prominence"];
    data.points
        .retain(|p| names.iter().all(|n| option(p, n).is_none()));
    assert_eq!(data.points.len(), 18);
    data
}

/// `threshold` as `with_min_difference`, which limits the difference at the edges of a
/// plateau. SciPy's is at its middle, so the two differ on a plateau (finding 093, "Fix").
fn find_peaks_by_difference(p: &Point) -> Outcome {
    let mut finder = PeakFinder::new(&p.inputs["x"]);
    limit(&mut finder, p);
    finder.with_min_difference(p.scalar("threshold"));
    if let Some(d) = distance(p) {
        finder.with_min_distance(d);
    }
    outcome(finder.find_peaks(), true)
}

/// Positions are exact and prominences are one rounded subtraction, so the errors are 0 or
/// the rounding of the reference (at most 2^-53 of max(|value|, scale)).
#[test]
fn find_peaks_fix_matches_reference() {
    let results = [
        Check {
            function: "find_peaks_fix::PeakFinder::find_peaks",
            dataset: "find_peaks",
            expected: &[],
        }
        .run(find_peaks),
        Check {
            function: "find_peaks_fix::PeakFinder::new",
            dataset: "find_peaks",
            expected: &[],
        }
        .run_on(points_without_limits(), find_peaks),
        Check {
            function: "find_peaks_fix::PeakFinder::new_with_x",
            dataset: "find_peaks",
            expected: &[],
        }
        .run(find_peaks_with_x),
        Check {
            function: "find_peaks_fix::PeakFinder::with_min_threshold",
            dataset: "find_peaks",
            expected: &[],
        }
        .run_on(points_with("threshold", 6), find_peaks),
        Check {
            function: "find_peaks_fix::PeakFinder::with_max_threshold",
            dataset: "find_peaks",
            expected: &[],
        }
        .run_on(points_with("threshold", 6), find_peaks_with_x),
        Check {
            function: "find_peaks_fix::PeakFinder::with_min_height",
            dataset: "find_peaks",
            expected: &[],
        }
        .run_on(points_with("height", 4), find_peaks),
        Check {
            function: "find_peaks_fix::PeakFinder::with_min_distance",
            dataset: "find_peaks",
            expected: &[],
        }
        .run_on(points_with("distance", 6), find_peaks),
        Check {
            function: "find_peaks_fix::PeakFinder::with_min_prominence",
            dataset: "find_peaks",
            expected: &[],
        }
        .run_on(points_with("prominence", 10), find_peaks),
        Check {
            function: "find_peaks_fix::PeakFinder::with_min_difference",
            dataset: "find_peaks",
            expected: &[Expected {
                finding: "093-find-peaks-index-sets",
                points: expected::MIN_DIFFERENCE,
            }],
        }
        .run_on(points_with("threshold", 6), find_peaks_by_difference),
        Check {
            function: "find_peaks_fix::PeakFinder::with_max_plateau_size",
            dataset: "argrelmax",
            expected: &[],
        }
        .run(|p| {
            let mut finder = PeakFinder::new(&p.inputs["x"]);
            outcome(finder.with_max_plateau_size(1).find_peaks(), false)
        }),
        Check {
            function: "find_peaks_fix::Peak::middle_position",
            dataset: "argrelmax",
            expected: &[],
        }
        .run(|p| {
            // The middle of a peak of one sample is that sample.
            let peaks = PeakFinder::new(&p.inputs["x"]).find_peaks();
            outcome(
                peaks
                    .into_iter()
                    .filter(|q| q.position.len() == 1)
                    .collect(),
                false,
            )
        }),
    ];
    finish("find-peaks-fix", &results);
    for result in results.iter().filter(|r| r.check.expected.is_empty()) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(
            worst <= f64::EPSILON / 2.0,
            "{}: {worst:e}",
            result.check.function
        );
    }
}

/// The peaks with every field, as text (`{:?}` prints a double so that it reads back as the
/// same double), or the message of a panic.
fn text<T: Debug>(f: impl FnOnce() -> T) -> Result<String, String> {
    catch_unwind(AssertUnwindSafe(f))
        .map(|v| format!("{v:?}"))
        .map_err(|e| match e.downcast::<String>() {
            Ok(message) => *message,
            Err(e) => (*e.downcast::<&str>().expect("a message")).to_owned(),
        })
}

/// Without equal neighbours, and without a prominence beside a distance, the release is right,
/// and the fix gives the same peaks with the same fields in the same order. For every
/// combination of limits, on 60 whole numbers that never repeat.
#[test]
fn other_peaks_are_those_of_the_release() {
    let y: Vec<f64> = (0..60).map(|i| f64::from(i * 37 % 61)).collect();
    let unlimited = f64::NAN;
    let mut found = 0;
    for height in [unlimited, 20.0, 35.0] {
        for difference in [unlimited, 0.0, 24.0, 25.0] {
            for (distance, prominence) in [
                (0, unlimited),
                (0, 24.0),
                (0, 26.0),
                (2, unlimited),
                (6, unlimited),
            ] {
                macro_rules! peaks {
                    ($finder:path) => {{
                        let mut finder = $finder(&y);
                        if !height.is_nan() {
                            finder.with_min_height(height);
                        }
                        if !difference.is_nan() {
                            finder.with_min_difference(difference);
                        }
                        if distance > 0 {
                            finder.with_min_distance(distance);
                        }
                        if !prominence.is_nan() {
                            finder.with_min_prominence(prominence);
                        }
                        finder.find_peaks()
                    }};
                }
                let fix = peaks!(PeakFinder::new);
                found += fix.len();
                let release = peaks!(find_peaks::PeakFinder::new);
                assert_eq!(format!("{release:?}"), format!("{fix:?}"));
            }
        }
    }
    assert!(found > 300, "{found}");
}

/// A peak at `position` with the differences at its edges and its height.
fn peak(
    position: std::ops::Range<usize>,
    left_diff: i32,
    right_diff: i32,
    height: i32,
) -> Peak<i32> {
    Peak {
        position,
        left_diff,
        right_diff,
        height: Some(height),
        prominence: None,
    }
}

/// Every field where the release is wrong: steps, plateaus of 1 to 4 samples, plateaus at both
/// ends, and the order of equal heights, for the limits at the middle and at the edges.
#[test]
fn plateaus_have_the_fields_of_their_definition() {
    let y = [5, 5, 1, 4, 4, 2, 2, 3, 0, 4, 4, 4, 1, 4, 4, 4, 4, 2, 7, 7];
    let two = peak(3..5, 3, 2, 4);
    let one = peak(7..8, 1, 3, 3);
    let three = peak(9..12, 4, 3, 4);
    let four = peak(13..17, 3, 2, 4);
    let mut finder = PeakFinder::new(&y);
    let all = vec![two.clone(), three.clone(), four.clone(), one.clone()];
    assert_eq!(finder.find_peaks(), all);
    let middles: Vec<usize> = all.iter().map(Peak::middle_position).collect();
    assert_eq!(middles, [3, 10, 14, 7]);
    // At the edges: at least 3 on both sides.
    finder.with_min_difference(3);
    assert_eq!(finder.find_peaks(), vec![three.clone()]);
    finder.with_min_difference(2);
    assert_eq!(
        finder.find_peaks(),
        [two.clone(), three.clone(), four.clone()]
    );
    // At the middle: 3 and 0 for two samples, 0 and 0 for three and four, 1 and 3 for one.
    let mut finder = PeakFinder::new(&y);
    finder.with_max_threshold(2);
    assert_eq!(finder.find_peaks(), [three.clone(), four.clone()]);
    finder.with_max_threshold(3);
    assert_eq!(finder.find_peaks(), all);
    finder.with_min_threshold(1);
    assert_eq!(finder.find_peaks(), vec![one.clone()]);
    finder.with_min_threshold(2);
    assert_eq!(finder.find_peaks(), []);
    // Of equal heights the last goes first: it removes the one 4 samples before it, not the
    // first; the lower peak, 7 samples away, goes last.
    let mut finder = PeakFinder::new(&y);
    finder.with_min_distance(5);
    assert_eq!(finder.find_peaks(), [two.clone(), four.clone()]);
    finder.with_min_distance(4);
    assert_eq!(finder.find_peaks(), all[..3]);
    let mut finder = PeakFinder::new(&y);
    finder.with_max_plateau_size(2);
    assert_eq!(finder.find_peaks(), [two, one]);
}

/// Prominences on both sides of a peak: the higher of the two valleys counts, each up to the
/// first value above the peak, and an equal value does not end it (SciPy 1.18.1 agrees).
#[test]
fn prominences_are_those_of_the_definition() {
    let y = [0, 9, 3, 5, 2, 5, 4, 6, 1, 8, 7, 9, 0];
    let mut finder = PeakFinder::new(&y);
    finder.with_min_prominence(0);
    let found = finder.find_peaks();
    let found: Vec<_> = found
        .iter()
        .map(|p| (p.position.start, p.prominence.expect("a prominence")))
        .collect();
    assert_eq!(found, [(1, 9), (11, 9), (9, 1), (7, 4), (3, 2), (5, 1)]);
}

/// Unsigned values, which the release cannot subtract.
#[test]
fn unsigned_values_have_peaks_too() {
    let y: [u8; 8] = [3, 0, 2, 5, 5, 1, 4, 0];
    let starts = |peaks: Vec<Peak<u8>>| peaks.iter().map(|p| p.position.start).collect::<Vec<_>>();
    assert_eq!(starts(PeakFinder::new(&y).find_peaks()), [3, 6]);
    let release = text(|| find_peaks::PeakFinder::new(&y).find_peaks());
    let message = release.expect_err("a panic");
    assert_eq!(message, "attempt to subtract with overflow");
    // Fewer than 3 values have no peak.
    for n in 0..3 {
        assert!(PeakFinder::new(&y[3..3 + n]).find_peaks().is_empty());
    }
}

/// Negative and NaN limits are refused, as in the release.
#[test]
fn limits_must_not_be_negative() {
    let y = [0.0, 1.0, 0.0];
    for bad in [-1.0, f64::NAN] {
        let refusal = |f: fn(&mut PeakFinder<f64, usize>, f64)| {
            text(|| f(&mut PeakFinder::new(&y), bad)).expect_err("a refusal")
        };
        let prominence = refusal(|p, v| {
            p.with_min_prominence(v);
        });
        assert_eq!(prominence, "Prominence must be positive!");
        let difference = refusal(|p, v| {
            p.with_min_difference(v);
        });
        assert_eq!(difference, "Difference must be positive!");
        let thresholds = [
            refusal(|p, v| {
                p.with_min_threshold(v);
            }),
            refusal(|p, v| {
                p.with_max_threshold(v);
            }),
        ];
        assert_eq!(thresholds, ["Threshold must be positive!"; 2]);
        let x = [0.0, 1.0, 2.0];
        let distance = text(|| {
            PeakFinder::new_with_x(&y, &x).with_min_distance(bad);
        });
        assert_eq!(distance, Err("Distance must be positive!".to_owned()));
    }
}
