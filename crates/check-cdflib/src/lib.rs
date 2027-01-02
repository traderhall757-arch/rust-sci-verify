//! Verification of [cdflib](https://crates.io/crates/cdflib) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-cdflib`, which also rewrites
//! `reports/cdflib-<version>.md`.

#[cfg(test)]
mod calls;
#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod expected_lower;
#[cfg(test)]
mod fix;
#[cfg(test)]
#[allow(clippy::float_cmp)]
mod fix_limits;
#[cfg(test)]
mod verify;
