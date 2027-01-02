//! Verification of [quad-rs](https://crates.io/crates/quad-rs) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-quad-rs`, which also rewrites
//! `reports/quad-rs-<version>.md` and, for the fix in
//! `fixes/quad-rs/`, `reports/quad-rs-fix-0.1.0.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
