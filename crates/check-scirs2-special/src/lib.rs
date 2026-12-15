//! Verification of [scirs2-special](https://crates.io/crates/scirs2-special)
//! against the committed reference data. Everything lives in the test module;
//! run with `cargo test -p check-scirs2-special`, which also rewrites
//! `reports/scirs2-special-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
