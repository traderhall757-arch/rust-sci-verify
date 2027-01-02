//! Verification of [special](https://crates.io/crates/special) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-special`, which also rewrites
//! `reports/special-<version>.md` and `reports/special-fix-<version>.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod fix_coefficients;
#[cfg(test)]
mod fix_limits;
#[cfg(test)]
mod verify;
