//! Verification of [butterworth](https://crates.io/crates/butterworth) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-butterworth`, which also rewrites
//! `reports/butterworth-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
