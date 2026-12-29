//! Items of scirs2-core 0.6.6 with the fix in `fixes/scirs2-core/` applied, so the harness can
//! verify them before they are offered upstream:
//!
//! - [`numeric::gammainc::standard_quantile`], which `gammaincinv`, `gammainccinv`, `chi2_ppf` and `chi2_isf` call,
//!   goes on with two steps of Newton's method with the logarithm of the tail where the probability is below
//!   1e-290, because such a tail has few digits (finding 202).
//!
//! The patch also forms ln x and ln a in `ln_gamma_prefix_dd` where x / a rounds to 0, instead of taking the power of two
//! of the quotient, which panicked in debug builds (finding 168). That function is not copied, because it is one line of
//! change among 500 lines that stay as they are; a test in the patch covers it, and `scripts/check_fixes.py` runs it.
//!
//! The module paths follow scirs2-core's. The quantile above 1e-290 and `ln_gamma_prefix` are scirs2-core's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from scirs2-core 0.6.6
//! (<https://github.com/cool-japan/scirs>, the crates.io source, by COOLJAPAN OU
//! (Team KitaSan)) after applying the patch. scirs2-core is licensed Apache-2.0; its
//! package holds no license text, so the text is in `LICENSE-APACHE-scirs2-core`. The
//! patch itself is written here and copies no code. Its sources: DLMF 8.7.1 (the power series of the lower tail) and
//! 8.9.2 (the continued fraction of the upper tail).
//!
//! **Verified accuracy** (`reports/scirs2-core-fix-0.1.0.md`, every point of every dataset right). The largest
//! relative error is 4.1e-14.

// The copied code stays as it is upstream.
#![allow(clippy::excessive_precision, clippy::float_cmp)]

/// scirs2-core's numeric functions that the patch changes.
pub mod numeric {
    pub mod gammainc;
}
