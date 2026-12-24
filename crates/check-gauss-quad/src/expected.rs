//! Points where gauss-quad is known to be wrong, one list per dataset (finding 107).
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. A point is
//! its inputs in the header's order: the pattern of samples, its repeats and
//! the step.

/// `trapezoid` on the dataset `trapezoid`: finding 107.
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

/// `simpson` on the dataset `simpson`: finding 107.
pub(crate) const SIMPSON: &[&[f64]] = &[
    // the sum is above the largest double: inf
    &[1e308, 1.5e308, 1.2e308, 1.0, 0.1],
    // long samples: digits lost in the plain sum
    &[0.1, 100001.0, 1.0],
    &[0.1, 1000001.0, 1.0],
    &[101.3, 100001.0, 0.01],
    &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 10001.0, 1.0],
    &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 100001.0, 1.0],
    &[20.1, 20.4, 19.8, 100001.0, 1.0],
];
