//! Verification of [quad-rs](https://crates.io/crates/quad-rs) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-quad-rs`, which also rewrites
//! `reports/quad-rs-<version>.md`.

#[cfg(test)]
mod verify;
