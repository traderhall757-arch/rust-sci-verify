//! Points where apodize is known to be wrong, one list per finding and function.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed upstream: update the
//! finding) or a failing point is not listed. A point is its inputs in the header's order: the
//! window code of `get_window`, the length and periodic (1 for the periodic window). All of them
//! are finding 277.

/// The cosine windows on `get_window`: length 1, finding 277.
pub(crate) const COSINE: &[&[f64]] = &[
    &[2.0, 1.0, 0.0],
    &[3.0, 1.0, 0.0],
    &[10.0, 1.0, 0.0],
    &[11.0, 1.0, 0.0],
    &[14.0, 1.0, 0.0],
];

/// `triangular_at` on `get_window`: Bartlett's window of length 1, finding 277.
pub(crate) const TRIANGULAR: &[&[f64]] = &[&[1.0, 1.0, 0.0]];
