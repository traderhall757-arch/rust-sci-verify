//! Verification of [gauss-quad](https://crates.io/crates/gauss-quad) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-gauss-quad`, which also rewrites
//! `reports/gauss-quad-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
