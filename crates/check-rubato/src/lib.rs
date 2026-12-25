//! Verification of [rubato](https://crates.io/crates/rubato) against the
//! committed reference data. Everything lives in the test modules; run with
//! `cargo test -p check-rubato`, which also rewrites
//! `reports/rubato-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
