//! Verification of [welch-sde](https://crates.io/crates/welch-sde) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-welch-sde`, which also rewrites
//! `reports/welch-sde-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
