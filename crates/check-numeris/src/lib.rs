//! Verification of [numeris](https://crates.io/crates/numeris) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-numeris`, which also rewrites
//! `reports/numeris-<version>.md` and, for the fix in
//! `fixes/numeris/`, `reports/numeris-fix-0.1.0.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
