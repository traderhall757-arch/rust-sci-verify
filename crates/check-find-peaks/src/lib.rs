//! Verification of [find_peaks](https://crates.io/crates/find_peaks) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-find-peaks`, which also rewrites
//! `reports/find_peaks-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
