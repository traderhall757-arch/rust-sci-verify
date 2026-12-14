//! Verification of [scirs2-signal](https://crates.io/crates/scirs2-signal)
//! against the committed reference data. Everything lives in the test module;
//! run with `cargo test -p check-scirs2-signal`, which also rewrites
//! `reports/scirs2-signal-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
