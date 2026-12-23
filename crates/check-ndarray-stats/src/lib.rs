//! Verification of [ndarray-stats](https://crates.io/crates/ndarray-stats) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-ndarray-stats`, which also rewrites
//! `reports/ndarray-stats-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
