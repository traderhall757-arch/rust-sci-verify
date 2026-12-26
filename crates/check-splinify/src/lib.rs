//! Verification of [splinify](https://crates.io/crates/splinify) against the committed
//! reference data. Everything lives in the test module; run with
//! `cargo test --manifest-path crates/check-splinify/Cargo.toml` (it needs gfortran), which
//! also rewrites `reports/splinify-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod verify;
