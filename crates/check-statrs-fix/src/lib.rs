//! Verification of `statrs-fix` (the statrs patch in `fixes/statrs/`) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-statrs-fix`, which also rewrites
//! `reports/statrs-fix-<version>.md`.
//!
//! A crate of its own rather than part of `check-statrs`: the statrs checks
//! take minutes, and the mutation tests of the fix need these checks to fail
//! within seconds (see the `mutants` job in `.github/workflows/ci.yml`).

#[cfg(test)]
mod coefficients;
#[cfg(test)]
mod densities;
#[cfg(test)]
mod discrete;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod hypothesis;
#[cfg(test)]
mod ranks;
#[cfg(test)]
mod verify;
#[cfg(test)]
mod watchdog;
