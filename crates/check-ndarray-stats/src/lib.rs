//! Verification of [ndarray-stats](https://crates.io/crates/ndarray-stats) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-ndarray-stats`, which also rewrites
//! `reports/ndarray-stats-<version>.md` and, for the fix in `fixes/ndarray-stats/`, `reports/ndarray-stats-fix-<version>.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
