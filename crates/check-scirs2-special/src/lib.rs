//! Verification of [scirs2-special](https://crates.io/crates/scirs2-special)
//! against the committed reference data, and of the fixes for it and for scirs2-core in
//! `crates/scirs2-special-fix` and `crates/scirs2-core-fix`. Everything lives in the test modules;
//! run with `cargo test -p check-scirs2-special`, which also rewrites
//! `reports/scirs2-special-<version>.md` and the reports of the two fixes.

#[cfg(test)]
mod calls;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
// The next two compare exact values too: 0, 1, infinity, and results that must be the same to the last bit.
#[cfg(test)]
#[allow(clippy::float_cmp)]
mod fix_core;
#[cfg(test)]
#[allow(clippy::float_cmp)]
mod fix_limits;
#[cfg(test)]
mod verify;
