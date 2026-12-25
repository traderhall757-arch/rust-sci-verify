//! Verification of [welch-sde](https://crates.io/crates/welch-sde) against the
//! committed reference data, and of `welch-sde-fix` (the patch in `fixes/welch-sde/`)
//! against the same data. Everything lives in the test modules; run with
//! `cargo test -p check-welch-sde`, which also rewrites `reports/welch-sde-<version>.md` and
//! `reports/welch-sde-fix-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
