//! Verification of [butterworth](https://crates.io/crates/butterworth) against the
//! committed reference data, and of `butterworth-fix` (the patch in `fixes/butterworth/`)
//! against the same data. Everything lives in the test modules; run with
//! `cargo test -p check-butterworth`, which also rewrites `reports/butterworth-<version>.md` and
//! `reports/butterworth-fix-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
