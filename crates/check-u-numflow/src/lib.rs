//! Verification of [u-numflow](https://crates.io/crates/u-numflow) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-u-numflow`, which also rewrites
//! `reports/u-numflow-<version>.md` and, for the fix in `fixes/u-numflow/`, `reports/u-numflow-fix-<version>.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
