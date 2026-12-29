//! Verification of [scirs2-integrate](https://crates.io/crates/scirs2-integrate) against the
//! committed reference data, and of `scirs2-integrate-fix` (the patch in `fixes/scirs2-integrate/`)
//! against the same data. Everything lives in the test modules; run with
//! `cargo test -p check-scirs2-integrate`, which also rewrites `reports/scirs2-integrate-<version>.md`
//! and `reports/scirs2-integrate-fix-<version>.md`.

#[cfg(test)]
mod calls;
#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
// These compare results that are to be the same number.
#[cfg(test)]
#[allow(clippy::float_cmp)]
mod fix_adaptive;
#[cfg(test)]
#[allow(clippy::float_cmp)]
mod fix_tanhsinh;
#[cfg(test)]
mod verify;
