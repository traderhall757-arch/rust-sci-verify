//! Verification of [anofox-statistics](https://crates.io/crates/anofox-statistics) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-anofox-statistics`, which also rewrites
//! `reports/anofox-statistics-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
