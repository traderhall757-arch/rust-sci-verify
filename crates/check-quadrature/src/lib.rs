//! Verification of [quadrature](https://crates.io/crates/quadrature) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-quadrature`, which also rewrites
//! `reports/quadrature-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
