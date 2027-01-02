//! Verification of [gauss-quad](https://crates.io/crates/gauss-quad) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-gauss-quad`, which also rewrites
//! `reports/gauss-quad-<version>.md` and, for the fix in
//! `fixes/gauss-quad/`, `reports/gauss-quad-fix-0.1.0.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
