//! Verification of [kendalls](https://crates.io/crates/kendalls) against the
//! committed reference data. Everything lives in the test modules; run with
//! `cargo test -p check-kendalls`, which also rewrites
//! `reports/kendalls-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
