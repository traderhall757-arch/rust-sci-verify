//! Verification of [savgol-rs](https://crates.io/crates/savgol-rs) against the
//! committed reference data. Everything lives in the test modules; run with
//! `cargo test -p check-savgol-rs`, which also rewrites
//! `reports/savgol-rs-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
