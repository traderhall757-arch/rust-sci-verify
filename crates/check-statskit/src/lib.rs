//! Verification of [statskit](https://crates.io/crates/statskit) against the
//! committed reference data. Everything lives in the test modules; run with
//! `cargo test -p check-statskit`, which also rewrites
//! `reports/statskit-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
