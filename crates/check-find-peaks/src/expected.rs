//! Points where find_peaks is known to be wrong, one list per finding and dataset.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. A point is
//! its inputs flattened in the header's order: the array `x`, then the options
//! (`NAN` is "no limit"). Finding 093 explains them.

const N: f64 = f64::NAN;
const INF: f64 = f64::INFINITY;

/// `PeakFinder::find_peaks` on `find_peaks`: 7 points (steps counted as
/// peaks, plateau middles rounded up, plateaus touching an end, threshold at
/// plateau edges, prominence filtered before distance).
pub(crate) const FIND_PEAKS: &[&[f64]] = &[
    &[
        0.0, 0.0, 2.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0, 2.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0, 2.0, 2.0,
        1.0, 1.0, N, N, N, N,
    ],
    &[
        0.0, 0.0, 2.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0, 2.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0, 2.0, 2.0,
        1.0, 1.0, N, N, N, 1.0,
    ],
    &[0.0, 5.0, 3.0, 3.0, 1.0, N, N, N, N],
    &[5.0, 5.0, 4.0, 6.0, 2.0, N, N, N, N],
    &[0.0, 2.0, 2.0, 0.0, N, N, N, N],
    &[
        0.0, 11.0, 9.5, 9.5, 9.5, 10.0, 0.0, 8.0, 0.0, N, N, 3.0, 1.0,
    ],
    &[0.0, 3.0, 3.0, 3.0, 0.0, N, 0.5, N, N],
];

/// The fix's `with_min_difference` as SciPy's `threshold`, on the points of `find_peaks`
/// that limit it: 1 point, a plateau. The method keeps its meaning (the difference at the
/// edges); `with_min_threshold`, which the fix adds, is right there.
pub(crate) const MIN_DIFFERENCE: &[&[f64]] = &[&[0.0, 3.0, 3.0, 3.0, 0.0, N, 0.5, N, N]];

/// `PeakFinder::find_peaks` with plateau size at most 1 on `argrelmax`:
/// 7 points (steps counted as peaks, a plateau touching the start, and a
/// non-finite first value that removes every peak).
pub(crate) const ARGRELMAX: &[&[f64]] = &[
    &[
        0.0, 0.0, 2.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0, 2.0, 2.0, 1.0, 1.0, 0.0, 0.0, 0.0, 2.0, 2.0,
        1.0, 1.0,
    ],
    &[0.0, 5.0, 3.0, 3.0, 1.0],
    &[5.0, 5.0, 4.0, 6.0, 2.0],
    &[N, 0.0, 1.0, 0.0],
    &[INF, 0.0, 1.0, 0.0],
    &[-INF, 0.0, 1.0, 0.0],
    &[N, 0.0, 1.0, 0.0, 2.0, 1.0],
];
