//! Verification of [linregress](https://crates.io/crates/linregress) against
//! the committed reference data. Everything lives in the test module; run with
//! `cargo test -p check-linregress`, which also rewrites
//! `reports/linregress-<version>.md` and, for the fix in `fixes/linregress/`, `reports/linregress-fix-<version>.md`.

#[cfg(test)]
mod clock;
#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;
