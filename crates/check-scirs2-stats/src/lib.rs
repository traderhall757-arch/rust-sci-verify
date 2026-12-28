//! Verification of [scirs2-stats](https://crates.io/crates/scirs2-stats) against the
//! committed reference data, and of `scirs2-stats-fix` (the patch in `fixes/scirs2-stats/`)
//! against the same data. Everything lives in the test modules; run with
//! `cargo test -p check-scirs2-stats`, which also rewrites `reports/scirs2-stats-<version>.md` and
//! `reports/scirs2-stats-fix-<version>.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod correlation_copies;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod fix_copies;
#[cfg(test)]
mod fix_correlation;
#[cfg(test)]
mod fix_distributions;
#[cfg(test)]
mod fix_hypothesis;
#[cfg(test)]
mod fix_summaries;
#[cfg(test)]
mod fix_tests;
#[cfg(test)]
mod hypothesis;
#[cfg(test)]
mod more_tests;
#[cfg(test)]
mod verify;
#[cfg(test)]
mod verify_copies;
#[cfg(test)]
mod verify_tests;
