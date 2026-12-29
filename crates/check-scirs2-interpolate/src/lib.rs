//! Verification of [scirs2-interpolate](https://crates.io/crates/scirs2-interpolate) against the
//! committed reference data, and of `scirs2-interpolate-fix` (the patch in `fixes/scirs2-interpolate/`)
//! against the same data. Everything lives in the test modules; run with
//! `cargo test -p check-scirs2-interpolate`, which also rewrites
//! `reports/scirs2-interpolate-<version>.md` and `reports/scirs2-interpolate-fix-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
// These compare results that are to be the same number.
#[cfg(test)]
#[allow(clippy::float_cmp)]
mod fix_limits;
#[cfg(test)]
mod verify;
