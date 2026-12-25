//! Verification of [find_peaks](https://crates.io/crates/find_peaks) against the
//! committed reference data, and of `find-peaks-fix` (the patch in `fixes/find_peaks/`)
//! against the same data. Everything lives in the test modules; run with
//! `cargo test -p check-find-peaks`, which also rewrites `reports/find_peaks-<version>.md` and
//! `reports/find-peaks-fix-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
