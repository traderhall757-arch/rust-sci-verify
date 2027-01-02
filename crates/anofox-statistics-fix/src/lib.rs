//! Items of anofox-statistics 0.10.1 with the fixes in `fixes/anofox-statistics/` applied, so
//! the harness can verify them before they are offered upstream:
//!
//! - [`pearson`], [`spearman`]: sums about the first value in twice the working precision and in units of the
//!   data's size; 1 - r^2 from the residuals; the interval by arsinh; NaN for a constant sample. (Findings 088,
//!   169, 170 and 335)
//! - [`kendall`]: the same for its p-value's tail, and NaN for a constant sample. (100 and 170)
//! - [`chisq_test`]: Yates' correction of at most |O - E|, which is exact for 2 x 2 tables; NaN for an empty row or
//!   column. (120, 184 and 186)
//! - [`t_test`], [`t_test_one_sample`]: the same sums, Welch's degrees of freedom from shares, and new tails and
//!   quantiles of Student's t distribution. (105, 183, 184, 185 and 334)
//! - [`wilcoxon_signed_rank`], [`mann_whitney_u`]: a normal tail that keeps its digits, and NaN without a
//!   difference. (119 and 184)
//! - [`ptukey`], [`qtukey`]: the studentized range by the trapezoidal rule, with an integral for each tail, for
//!   every number of degrees of freedom above 0. (122 and 204)
//!
//! The module paths follow anofox-statistics's, and each file here with copied items has the path of the
//! upstream file they come from. What the patch leaves as it is comes from the release: the `mod.rs` files hold
//! short stand-ins that say so. The patch also gives the crate's other tests the new distributions, by their `use`
//! lines only; the crate's own tests cover those. The unit tests in `utils` and `posthoc` are the patch's.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from anofox-statistics 0.10.1 (the crates.io
//! source) after applying the patch. anofox-statistics is licensed MIT; the text is in
//! `LICENSE-MIT-anofox-statistics`. The patch itself is written here and copies no code of others. Its sources:
//! T. J. Dekker, Numer. Math. 18 (1971) 224-242 (twice the working precision); C. Chiarella and A. Reichel, Math.
//! Comp. 22 (1968) 137-143, and D. B. Hunter and T. Regan, Math. Comp. 26 (1972) 539-541 (the normal tail); DLMF
//! 8.17.8 and 8.17.20, and A. R. DiDonato and A. H. Morris, ACM Trans. Math. Softw. 18 (1992) 360-373 (Student's t);
//! L. N. Trefethen and J. A. C. Weideman, SIAM Rev. 56 (2014) 385-458 (the studentized range).
//!
//! **Verified accuracy** (`reports/anofox-statistics-fix-0.1.0.md`, every point of every dataset
//! right). The largest relative errors: 1.6e-14 for `pearson` and 1.1e-13 for its interval, 8.7e-15 for `spearman`,
//! 9.7e-15 for `kendall`, 3.2e-14 for `chisq_test`, 1.5e-14 for `t_test` and 2.0e-13 for its limits, 6.9e-14 for
//! `t_test_one_sample`, 2.8e-15 for `wilcoxon_signed_rank`, 2.0e-15 for `mann_whitney_u`, 3.7e-14 for `ptukey` and
//! 5.3e-15 for `qtukey`.
//!
//! Limits: a limit of an interval that cancels to nearly 0 has the error of the data's size, not of its own.

// The copied code stays as it is upstream: it compares with exact values.
#![allow(clippy::float_cmp)]

mod categorical;
// The time limit of the checks, for the patch's unit tests.
#[cfg(test)]
#[path = "../../check-anofox-statistics/src/clock.rs"]
mod clock;
mod correlation;
mod nonparametric;
mod parametric {
    pub(crate) mod ttest;

    pub(crate) use anofox_statistics::parametric::{
        Alternative, TTestConfInt, TTestKind, TTestResult,
    };
}
mod posthoc {
    pub(crate) mod tukey_dist;
}
mod utils {
    pub(crate) mod centered;
    pub(crate) mod dist;
    pub(crate) mod students_t;
}
mod error {
    pub(crate) use anofox_statistics::{Result, StatError};
}

pub use categorical::chisq::chisq_test;
pub use correlation::{kendall::kendall, pearson::pearson, spearman::spearman};
pub use nonparametric::wilcoxon::{mann_whitney_u, wilcoxon_signed_rank};
pub use parametric::ttest::{t_test, t_test_one_sample};
pub use posthoc::tukey_dist::{ptukey, qtukey};
