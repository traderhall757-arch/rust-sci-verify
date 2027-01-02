//! Verification of [ndarray-interp](https://crates.io/crates/ndarray-interp) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-ndarray-interp`, which also rewrites
//! `reports/ndarray-interp-<version>.md` and, for the fix in `fixes/ndarray-interp/`, `reports/ndarray-interp-fix-<version>.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
