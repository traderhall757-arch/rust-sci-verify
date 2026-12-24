//! Verification of [numeris](https://crates.io/crates/numeris) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-numeris`, which also rewrites
//! `reports/numeris-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
