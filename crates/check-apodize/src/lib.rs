//! Verification of [apodize](https://crates.io/crates/apodize) against the
//! committed reference data. Everything lives in the test modules; run with
//! `cargo test -p check-apodize`, which also rewrites
//! `reports/apodize-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
