//! Verification of [sci-rs](https://crates.io/crates/sci-rs) against the
//! committed reference data, and of `sci-rs-fix` (the patch in
//! `fixes/sci-rs/`) against the same data. Everything lives in the test
//! modules; run with `cargo test -p check-sci-rs`, which also rewrites
//! `reports/sci-rs-<version>.md` and `reports/sci-rs-fix-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
