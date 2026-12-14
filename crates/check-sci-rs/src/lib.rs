//! Verification of [sci-rs](https://crates.io/crates/sci-rs) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-sci-rs`, which also rewrites
//! `reports/sci-rs-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
