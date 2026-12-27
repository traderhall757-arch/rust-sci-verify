//! Items of scirs2-stats 0.6.6 with the fixes in `fixes/scirs2-stats/` applied, so
//! the harness can verify them before they are offered upstream. The patches are a series:
//!
//! 1. The spectral densities (`findings/128-scirs2-stats-periodogram-odd-length.md`):
//!    [`spectral_density::periodogram`], [`spectral_density::welch`],
//!    [`spectral_density::bartlett`] and [`spectral_density::cross_spectral_density`] double the last
//!    bin of an odd length as the others, because only an even length has a Nyquist frequency.
//! 2. The correlations, the regression line and Student's t (findings 171 to 174, 177, 178, 302
//!    and 303). [`correlation`] and [`regression::linear::linregress`] form their sums of squares and
//!    products in the private module `centered`: relative to the first value and a power of two, with
//!    compensated sums, so that neither the size of the data nor its distance from 0 costs
//!    digits, and with `1 - r^2` from the residuals next to a line. The p-values come from
//!    [`distributions::student_t`]'s new upper tail, on the side that the alternative asks for
//!    and for every number of pairs above 2; `kendalltau` counts the ties in its variance.
//!
//! The module paths follow scirs2-stats's, and each file here has the path of the
//! upstream file its items come from. The error and result types and `Window` are scirs2-stats's own.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix.items]` are copied verbatim from scirs2-stats 0.6.6
//! (<https://github.com/cool-japan/scirs>, the crates.io source, by COOLJAPAN OU
//! (Team KitaSan)) after applying the patches. scirs2-stats is licensed Apache-2.0; its
//! package holds no license text, so the text is in `LICENSE-APACHE-scirs2-stats`. The
//! patches themselves are written here and copy no code. Their sources: the definition of the one-sided
//! density; Ogita, Rump and Oishi, SIAM J. Sci. Comput. 26 (2005) 1955-1988 (algorithms Sum2 and
//! Dot2); DLMF 8.17.20 and 5.11.14, and DiDonato and Morris, ACM Trans. Math. Softw. 18 (1992) 360-373,
//! section 9 (the incomplete beta function for `b = 1/2`); Kendall, Rank Correlation Methods,
//! chapter 4 (the variance with ties).
//!
//! **Verified accuracy** (`reports/scirs2-stats-fix-0.1.0.md`, every point of every dataset
//! right). The errors relative to max(|value|, scale), with the scale of the dataset's header, are at most
//! - 2e-15 for the densities on `periodogram`;
//! - 7.1e-14 for `StudentT::cdf` and `sf` on `t_cdf` and `t_sf`;
//! - 9.5e-15 for the correlations and their p-values on `pearsonr`, `pearsonr_offset`, `spearmanr`,
//!   `kendalltau`, `kendalltau_long` and `pointbiserialr`, 1.6e-14 on `pearsonr_near` and 4.2e-14 on
//!   `partial_corr`;
//! - 8.0e-15 for `linregress` on `linregress` and `pearsonr_offset`.
//!
//! Off the grid: the section "Fix" of each finding. Student's t is within 1.9e-13 for up to 1e9
//! degrees of freedom and tails down to 1e-290. Speed: `linregress` and the p-value of
//! `pearsonr` cost more than in the release (19 instead of 1.8 microseconds for 1,000 pairs, and 19
//! instead of 12); `kendalltau` and `pearson_r` cost less from 100 pairs up, and Student's t always.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::excessive_precision,
    clippy::float_cmp,
    clippy::manual_clamp,
    clippy::manual_range_contains,
    clippy::needless_range_loop
)]

mod centered;
pub mod correlation;
/// The distributions of scirs2-stats.
pub mod distributions {
    pub mod student_t;
}
/// The regressions of scirs2-stats.
pub mod regression {
    pub mod linear;
}
pub mod spectral_density;

// The paths by which the copies name what the patches leave as it is.
use scirs2_stats::{error, error_standardization};
