//! Verification of [anofox-statistics](https://crates.io/crates/anofox-statistics) against
//! the committed reference data, and of the fix for it in `crates/anofox-statistics-fix`. Everything lives in the
//! test modules; run with `cargo test -p check-anofox-statistics`, which also rewrites
//! `reports/anofox-statistics-<version>.md` and the fix's report.

#[cfg(test)]
mod calls;
#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
// Compares exact values too: 0, 1, infinity, and results that must be the same to the last bit.
#[cfg(test)]
#[allow(clippy::float_cmp)]
mod fix_limits;
#[cfg(test)]
mod verify;
