//! Verification of [cdflib](https://crates.io/crates/cdflib) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-cdflib`, which also rewrites
//! `reports/cdflib-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
