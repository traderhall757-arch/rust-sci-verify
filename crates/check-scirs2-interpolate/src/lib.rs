//! Verification of [scirs2-interpolate](https://crates.io/crates/scirs2-interpolate) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-scirs2-interpolate`, which also rewrites
//! `reports/scirs2-interpolate-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
