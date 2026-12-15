//! Verification of [xsf](https://crates.io/crates/xsf) against the committed
//! reference data. Everything lives in the test module; run with
//! `cargo test -p check-xsf`, which also rewrites `reports/xsf-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
