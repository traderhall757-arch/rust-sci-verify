//! Verification of [lsap](https://crates.io/crates/lsap) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-lsap`, which also rewrites
//! `reports/lsap-<version>.md` and, for the fix in `fixes/lsap/`, `reports/lsap-fix-<version>.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
