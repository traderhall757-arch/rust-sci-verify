//! Points where quadrature is known to be wrong, one list per finding and dataset.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. A point is
//! its inputs in the header's order: the integrand's code and its parameters p
//! and q, then the limits.

/// `integrate` on `quad`: powers infinite at 0, peaks narrower than about a
/// thirtieth of the range, |x - q| and steps.
pub(crate) const QUAD: &[&[f64]] = &[
    // power
    &[0.0, -0.5, 0.0, 0.0, 1.0],
    &[0.0, -0.75, 0.0, 0.0, 1.0],
    &[0.0, -0.9, 0.0, 0.0, 1.0],
    // lorentz
    &[4.0, 0.03, 0.0, -1.0, 1.0],
    &[4.0, 0.01, 0.0, -1.0, 1.0],
    &[4.0, 0.001, 0.0, -1.0, 1.0],
    &[4.0, 0.0001, 0.0, -1.0, 1.0],
    &[4.0, 1e-06, 0.0, -1.0, 1.0],
    &[4.0, 0.03, 0.3, 0.0, 1.0],
    &[4.0, 0.01, 0.3, 0.0, 1.0],
    &[4.0, 0.001, 0.3, 0.0, 1.0],
    &[4.0, 0.0001, 0.3, 0.0, 1.0],
    // kink
    &[6.0, 0.0, 0.5, 0.0, 1.0],
    &[6.0, 0.0, 0.3, 0.0, 1.0],
    &[6.0, 0.0, 0.3333333333333333, 0.0, 1.0],
    &[6.0, 0.0, 0.0, -1.0, 1.0],
    &[6.0, 0.0, 0.0, -1.0, 2.0],
    // step
    &[7.0, 0.0, 0.5, 0.0, 1.0],
    &[7.0, 0.0, 0.3, 0.0, 1.0],
    &[7.0, 0.0, 0.3333333333333333, 0.0, 1.0],
];
