//! Verification of [quadrature](https://crates.io/crates/quadrature) against the
//! committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-quadrature`, which also rewrites
//! `reports/quadrature-<version>.md` and, for the fix in
//! `fixes/quadrature/`, `reports/quadrature-fix-0.1.0.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
