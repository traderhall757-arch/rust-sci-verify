//! Verification of [libm](https://crates.io/crates/libm) against the committed
//! reference data. Everything lives in the test module; run with
//! `cargo test -p check-libm`, which also rewrites `reports/libm-<version>.md`.

#[cfg(test)]
mod verify;
