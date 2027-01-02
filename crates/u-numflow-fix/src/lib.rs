//! Items of u-numflow 0.17.0 with the fix in `fixes/u-numflow/` applied, so the harness can verify them before they are
//! offered upstream. Root causes and evidence: `findings/143-u-numflow-box-cox-small-lambda.md`,
//! `findings/237-u-numflow-skewness-kurtosis.md` and `findings/341-u-numflow-inverse-box-cox.md`.
//!
//! The patch changes:
//! - skewness and kurtosis, the moment coefficients and the adjusted ones, share one calculation of the central moments:
//!   in units of the deviations' own size, without the rounding error of the mean, and `None` for constant data;
//! - `box_cox` takes the logarithm only for a lambda that is 0 to all digits;
//! - `inverse_box_cox` does too, and takes `ln_1p` instead of rounding `1 + lambda * y`.
//!
//! **Left out:** `estimate_lambda`, where the patch only takes the transform's new formula. Its result is that of a
//! search to 1e-6 (`docs/status.md`, question 15); the upstream tests cover it.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from u-numflow 0.17.0 (<https://github.com/iyulab/u-numflow>, the crates.io source) after applying the patch. u-numflow is
//! licensed MIT (`LICENSE-MIT-u-numflow`). The patch itself is written here from the definitions of the functions and copies
//! no code.
//!
//! **Verified accuracy** (`reports/u-numflow-fix-0.1.0.md`): every point, worst error 4.0e-15 for skewness and kurtosis, 3.1e-14 for the transform and 1.0e-14 for its inverse. Off the grid: the findings' sections "Fix".
//!
//! The copies keep upstream formatting, hence the `rustfmt::skip`; the comparisons with `==` are meant to be exact.
#![allow(clippy::float_cmp)]

#[rustfmt::skip]
pub mod stats;
#[rustfmt::skip]
pub mod transforms;
