//! Verification of [ndarray-interp](https://crates.io/crates/ndarray-interp) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-ndarray-interp`, which also rewrites
//! `reports/ndarray-interp-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
