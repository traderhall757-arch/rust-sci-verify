//! Points where windowfunctions is known to be wrong, one list per finding and
//! dataset.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. A point is
//! its inputs in the header's order: length, sym (1 for the symmetric window).
//! Finding 129 explains them.

/// `window` with `WindowFunction::Hann` on `hann`: 2 points, the symmetric
/// windows of length 0 (a panic from `length - 1` underflowing) and 1 (NaN
/// from 0 / 0).
pub(crate) const HANN: &[&[f64]] = &[&[0.0, 1.0], &[1.0, 1.0]];
