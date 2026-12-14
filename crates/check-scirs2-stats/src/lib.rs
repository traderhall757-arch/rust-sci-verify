//! Verification of [scirs2-stats](https://crates.io/crates/scirs2-stats)
//! against the committed reference data. Everything lives in the test module;
//! run with `cargo test -p check-scirs2-stats`, which also rewrites
//! `reports/scirs2-stats-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
