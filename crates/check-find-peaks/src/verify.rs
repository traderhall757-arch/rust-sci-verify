use find_peaks::{Peak, PeakFinder};
use harness::{Check, Expected, Outcome, Point, finish};

use crate::expected;

/// The scalar option `name`, or `None` where the dataset says "no limit" (NaN).
pub(crate) fn option(p: &Point, name: &str) -> Option<f64> {
    let v = p.scalar(name);
    (!v.is_nan()).then_some(v)
}

/// Peak positions as the crate reports them (`Peak::middle_position`), in
/// increasing order, as floats for the harness.
fn sorted(mut peaks: Vec<Peak<f64>>) -> Vec<Peak<f64>> {
    peaks.sort_by_key(Peak::middle_position);
    peaks
}

/// `scipy.signal.find_peaks` with its lower limits on the crate's
/// `PeakFinder`. The prominence limit is always set (0 when the point has
/// none, which removes no peak) because the crate only computes prominences
/// when it filters by them. SciPy's `distance` keeps peaks at least
/// ceil(distance) samples apart; the crate's integer `with_min_distance`
/// keeps those at least that many apart, so ceil(distance) is passed.
fn find_peaks(p: &Point) -> Outcome {
    let x = &p.inputs["x"];
    let mut pf = PeakFinder::new(x);
    if let Some(h) = option(p, "height") {
        pf.with_min_height(h);
    }
    if let Some(t) = option(p, "threshold") {
        pf.with_min_difference(t);
    }
    if let Some(d) = option(p, "distance") {
        // The grid's distances are small positive whole or half numbers.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        pf.with_min_distance(d.ceil() as usize);
    }
    pf.with_min_prominence(option(p, "prominence").unwrap_or(0.0));
    let peaks = sorted(pf.find_peaks());
    #[allow(clippy::cast_precision_loss)]
    let positions = peaks.iter().map(|q| q.middle_position() as f64).collect();
    let prominences = peaks
        .iter()
        .map(|q| q.prominence.unwrap_or(f64::NAN))
        .collect();
    Outcome::Value(vec![positions, prominences])
}

/// `scipy.signal.argrelmax` (order 1): the samples greater than both
/// neighbours. On the crate these are the peaks whose plateau is one sample
/// wide, so the plateau size is limited to 1 and no other limit is set.
fn argrelmax(p: &Point) -> Outcome {
    let x = &p.inputs["x"];
    let peaks = sorted(PeakFinder::new(x).with_max_plateau_size(1).find_peaks());
    #[allow(clippy::cast_precision_loss)]
    let positions = peaks.iter().map(|q| q.middle_position() as f64).collect();
    Outcome::Value(vec![positions])
}

#[test]
fn find_peaks_matches_reference() {
    let results = [
        Check {
            function: "find_peaks::PeakFinder::find_peaks",
            dataset: "find_peaks",
            expected: &[Expected {
                finding: "093-find-peaks-index-sets",
                points: expected::FIND_PEAKS,
            }],
        }
        .run(find_peaks),
        Check {
            function: "find_peaks::PeakFinder::find_peaks (max plateau size 1)",
            dataset: "argrelmax",
            expected: &[Expected {
                finding: "093-find-peaks-index-sets",
                points: expected::ARGRELMAX,
            }],
        }
        .run(argrelmax),
    ];
    finish("find_peaks", &results);
}
