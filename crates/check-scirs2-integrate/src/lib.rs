//! Verification of [scirs2-integrate](https://crates.io/crates/scirs2-integrate) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-scirs2-integrate`, which also rewrites
//! `reports/scirs2-integrate-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
