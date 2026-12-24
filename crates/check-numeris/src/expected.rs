//! Points where numeris is known to be wrong, one list per finding and dataset.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. A point is
//! its inputs in the header's order: the integrand's code and its parameters p
//! and q, then the limits.

/// `adaptive_simpson` on `quad`: the waves 1 + cos(p x) with 4, 8, 16, 20 and 32
/// whole periods in the range, for which the first five samples are equal: 2
/// instead of 1.
pub(crate) const QUAD_PERIODS: &[&[f64]] = &[
    // wave
    &[3.0, 25.132741228718345, 0.0, 0.0, 1.0],
    &[3.0, 50.26548245743669, 0.0, 0.0, 1.0],
    &[3.0, 100.53096491487338, 0.0, 0.0, 1.0],
    &[3.0, 125.66370614359172, 0.0, 0.0, 1.0],
    &[3.0, 201.06192982974676, 0.0, 0.0, 1.0],
];

/// `adaptive_simpson` on `quad`: `MaxDepthExceeded` where f is infinite or has an
/// infinite slope at an end, or a jump.
pub(crate) const QUAD_ERROR: &[&[f64]] = &[
    // power
    &[0.0, 0.25, 0.0, 0.0, 1.0],
    &[0.0, -0.1, 0.0, 0.0, 1.0],
    &[0.0, -0.25, 0.0, 0.0, 1.0],
    &[0.0, -0.5, 0.0, 0.0, 1.0],
    &[0.0, -0.75, 0.0, 0.0, 1.0],
    &[0.0, -0.9, 0.0, 0.0, 1.0],
    // log
    &[1.0, 0.0, 0.0, 0.0, 1.0],
    // step
    &[7.0, 0.0, 0.5, 0.0, 1.0],
    &[7.0, 0.0, 0.3, 0.0, 1.0],
    &[7.0, 0.0, 0.3333333333333333, 0.0, 1.0],
    // circle
    &[8.0, 0.0, 0.0, -1.0, 1.0],
];

/// `trapezoid` on the dataset `trapezoid`: finding 228.
pub(crate) const TRAPEZOID: &[&[f64]] = &[
    // the sum is above the largest double: inf
    &[1e308, 1.5e308, 1.2e308, 1.0, 0.1],
    // long samples: digits lost in the plain sum
    &[0.1, 10001.0, 1.0],
    &[0.1, 100001.0, 1.0],
    &[0.1, 1000001.0, 1.0],
    &[101.3, 10001.0, 0.01],
    &[101.3, 100001.0, 0.01],
    &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 100001.0, 1.0],
    &[20.1, 20.4, 19.8, 100001.0, 1.0],
];

/// `simpson` on the dataset `simpson`: finding 228.
pub(crate) const SIMPSON: &[&[f64]] = &[
    // the sum is above the largest double: inf
    &[1e308, 1.5e308, 1.2e308, 1.0, 0.1],
    // long samples: digits lost in the plain sum
    &[0.1, 100001.0, 1.0],
    &[0.1, 1000001.0, 1.0],
    &[101.3, 10001.0, 0.01],
    &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 100001.0, 1.0],
    &[20.1, 20.4, 19.8, 100001.0, 1.0],
];
