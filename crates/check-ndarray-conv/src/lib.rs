//! Verification of [ndarray-conv](https://crates.io/crates/ndarray-conv)
//! against the committed reference data. Everything lives in the test module;
//! run with `cargo test -p check-ndarray-conv`, which also rewrites
//! `reports/ndarray-conv-<version>.md`.

#[cfg(test)]
mod verify;
