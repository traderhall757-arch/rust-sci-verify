//! Verification of [windowfunctions](https://crates.io/crates/windowfunctions)
//! against the committed reference data. Everything lives in the test module;
//! run with `cargo test -p check-windowfunctions`, which also rewrites
//! `reports/windowfunctions-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
