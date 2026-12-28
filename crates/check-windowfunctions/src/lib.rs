//! Verification of [windowfunctions](https://crates.io/crates/windowfunctions) against the
//! committed reference data, and of `windowfunctions-fix` (the patch in `fixes/windowfunctions/`)
//! against the same data. Everything lives in the test modules; run with
//! `cargo test -p check-windowfunctions`, which also rewrites `reports/windowfunctions-<version>.md` and
//! `reports/windowfunctions-fix-<version>.md`.

#[cfg(test)]
mod expected;
#[cfg(test)]
mod fix;
#[cfg(test)]
mod verify;

#[cfg(test)]
mod red {
    #[test]
    fn red() {
        assert_eq!(1, 2);
    }
}
