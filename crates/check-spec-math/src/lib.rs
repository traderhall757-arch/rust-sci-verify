//! Verification of [spec_math](https://crates.io/crates/spec_math) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-spec-math`, which also rewrites
//! `reports/spec_math-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
