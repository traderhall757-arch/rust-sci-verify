//! Verification of [good_lp](https://crates.io/crates/good_lp) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-good-lp`, which also rewrites
//! `reports/good_lp-<version>.md`.

#[cfg(test)]
mod verify;
