//! Verification of [num-integer](https://crates.io/crates/num-integer) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-num-integer`, which also rewrites
//! `reports/num-integer-<version>.md`.

#[cfg(test)]
mod verify;
