//! Verification of [biquad](https://crates.io/crates/biquad) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-biquad`, which also rewrites
//! `reports/biquad-<version>.md`.

#[cfg(test)]
mod verify;
