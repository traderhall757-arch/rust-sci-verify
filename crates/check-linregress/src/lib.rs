//! Verification of [linregress](https://crates.io/crates/linregress) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-linregress`, which also rewrites
//! `reports/linregress-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
