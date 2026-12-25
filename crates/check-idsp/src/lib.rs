//! Verification of [idsp](https://crates.io/crates/idsp) against the
//! committed reference data. Everything lives in the test modules; run with
//! `cargo test -p check-idsp`, which also rewrites
//! `reports/idsp-<version>.md`.

#[cfg(test)]
mod verify;
