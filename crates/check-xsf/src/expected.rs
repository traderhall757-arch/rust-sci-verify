//! Points where xsf is known to be wrong, one list per finding and dataset.
//!
//! Each list is exact: CI fails if a listed point stops failing (fixed
//! upstream: update the finding) or a failing point is not listed. The
//! lists were produced from the harness output for the pinned version;
//! the findings files explain them.

/// `xsf::bessel_k0` on `k0`: 2 points, odd multiples of the smallest
/// subnormal double (`0.5 * x` rounds).
pub(crate) const BESSEL_K0: &[&[f64]] = &[&[5e-324], &[1.5e-323]];
