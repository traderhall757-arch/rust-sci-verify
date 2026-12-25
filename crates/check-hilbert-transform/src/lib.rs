//! Verification of [hilbert_transform](https://crates.io/crates/hilbert_transform) against the
//! committed reference data. Everything lives in the test modules; run with
//! `cargo test -p check-hilbert-transform`, which also rewrites
//! `reports/hilbert_transform-<version>.md`.

#[cfg(test)]
mod verify;
