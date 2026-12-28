//! Verification of [scirs2-signal](https://crates.io/crates/scirs2-signal)
//! against the committed reference data, and of `scirs2-signal-fix` (the patch
//! in `fixes/scirs2-signal/`) against the same data. Everything lives in the
//! test modules; run with `cargo test -p check-scirs2-signal`, which also
//! rewrites `reports/scirs2-signal-<version>.md` and
//! `reports/scirs2-signal-fix-<version>.md`.

#[cfg(test)]
mod distributions;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod fix_spectra;
#[cfg(test)]
mod leads;
#[cfg(test)]
mod roots;
#[cfg(test)]
mod verify;
