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
//! 3. The hypothesis tests (findings 187 to 195, 205, 221 and 305 to 309). [`tests::ttest`] and
//!    [`tests::anova`] take the sums of `centered` and the upper tails of their distributions;
//!    [`tests::chi2_test`] and [`contingency::chi2_contingency`] work with `O N - R C`, which is exact for
//!    counts, and scirs2-core's chi-square tail, as [`distributions::chi_square`] does; the rank tests of
//!    [`tests::nonparametric`] and [`nonparametric`] share one normal approximation, with ties, zeros
//!    and the correction in the right direction; [`tests::anova::tukey_hsd`] integrates the
//!    studentized range distribution.
//! 4. The distributions (findings 165 to 168, 200 to 202, 209, 210, 246 and 310). The densities, tails and
//!    quantiles of [`distributions::beta`] come from the private module `incomplete_beta`, those of
//!    [`distributions::gamma`] and [`distributions::chi_square`] from scirs2-core through the private module
//!    `incomplete_gamma`; [`distributions::student_t`] has a new density and the normal distribution as its
//!    limit; [`distributions::multivariate::normal`] keeps the logarithm of the determinant; the default
//!    quantiles in [`traits`] search down to neighbouring numbers.
//! 5. The summaries and the density estimates (findings 121, 179, 206 to 208, 222, 223, 239 and 240). [`skew`],
//!    [`kurtosis`] and [`normalize_inplace`] take the sums of `centered`; [`iqr`], [`iqr_simd`] and
//!    [`quantile_simd`] share one selection and one table of interpolation methods, and a range is formed
//!    from differences; [`kde`] has no density without a bandwidth, and [`mixture_models::kde`] divides by the
//!    integral of its kernel in every dimension.
//! 6. The F distribution, more quantiles and tests (findings 311 to 318). [`distributions::f`] and the quantiles of
//!    [`distributions::student_t`] use `incomplete_beta`; [`survival`], [`causal::conditional_independence`],
//!    [`panel::random_effects`] and the rank tests take scirs2-core's chi-square tail in place of their own;
//!    [`tests::normality`] has a new omnibus test and Kolmogorov's distribution, and the two versions of
//!    each test share a statistic.
//! 7. The correlations with other names (320) call the code of [`correlation::pearson_r`],
//!    [`correlation::spearman_r`] and [`correlation::partial_corr`]; a sample with a NaN has no ranks and no
//!    quartiles (319).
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
//! chapter 4 (the variance with ties); Lehmann, Nonparametrics, 1975, and Cureton, J. Amer. Statist.
//! Assoc. 62 (1967) 1068-1069 (the variances of the rank sums); the definition of the studentized range; DLMF
//! 8.17.22 (the continued fraction of the incomplete beta function), 8.7.1 and 8.9.2 (the incomplete
//! gamma function); Takahasi and Mori, Publ. RIMS 9 (1974) 721-741 (the double-exponential change of variables);
//! DLMF 5.19.4 (the volume of a ball); D'Agostino, Biometrika 57 (1970) 679-681, and Anscombe and Glynn, Biometrika
//! 70 (1983) 227-234 (the omnibus test); Smirnov, Ann. Math. Statist. 19 (1948) 279-281, DLMF 20.7.32 and Hodges, Ark.
//! Mat. 3 (1958) 469-486 (the Kolmogorov-Smirnov test); Mantel, Cancer Chemother. Rep. 50 (1966) 163-170 (the
//! log-rank test).
//!
//! **Verified accuracy** (`reports/scirs2-stats-fix-0.1.0.md`, every point of every dataset
//! right). The errors relative to max(|value|, scale), with the scale of the dataset's header, are at most
//! - 2e-15 for the densities on `periodogram`;
//! - 7.1e-14 for `StudentT::cdf` and `sf` on `t_cdf` and `t_sf`;
//! - 9.5e-15 for the correlations and their p-values on `pearsonr`, `pearsonr_offset`, `spearmanr`,
//!   `kendalltau`, `kendalltau_long` and `pointbiserialr`, 1.6e-14 on `pearsonr_near` and 4.2e-14 on
//!   `partial_corr`;
//! - 8.0e-15 for `linregress` on `linregress` and `pearsonr_offset`;
//! - 2.6e-15 for `ChiSquare::cdf` and `sf` on `gamma_cdf` and `gamma_sf`;
//! - 7.2e-15 for the tests of tables on `chi2_contingency` and `chi2_contingency_near`, 1.2e-14 for the
//!   G-test on `chi2_contingency_g` and 1.3e-13 for `chi2_gof` on `chisquare`;
//! - 1.5e-14 for `ttest_ind` on `ttest_ind`, `ttest_ind_offset` and `ttest_ind_constant`, 3.2e-14 for
//!   `ttest_ind_from_stats` on `ttest_ind`, 6.9e-14 for `ttest_1samp` and `ttest_rel` on `ttest_1samp`;
//! - 2.4e-15 for the rank tests on `wilcoxon` and `mannwhitneyu`;
//! - 3.0e-14 for `tukey_hsd` on `studentized_range_sf` and 1.2e-13 for `one_way_anova` on `f_oneway`;
//! - 7.3e-14 for the densities on `t_pdf`, `gamma_pdf` and `chi2_pdf`, and 3.6e-14 on `beta_pdf`;
//! - 4.7e-14 for the tails on `beta_cdf` and `beta_sf`, and 2.6e-15 on `gamma_cdf` and `gamma_sf`;
//! - 4.0e-14 for the quantiles on `gamma_ppf`, `gamma_isf` and `chi2_isf`, 1.3e-13 on `betaincinv` and 8.1e-15 on
//!   `beta_isf`; 7.4e-16 for the default quantiles on `rv_continuous_ppf`;
//! - 1.9e-15 for `MultivariateNormal` on `multivariate_normal_logpdf` and 9.7e-12 on
//!   `multivariate_normal_logpdf_near`;
//! - 6.9e-16 for the quartiles on `iqr` and `iqr_offset`, 5.1e-15 for `skew` on `skew` and `skew_offset`, 3.5e-16 for
//!   `kurtosis` on `kurtosis` and `kurtosis_offset`, 2.6e-16 for `normalize_inplace` on `zscore` and `zscore_offset`;
//! - 8.9e-15 for the density estimates on `gaussian_kde`, `gaussian_kde_offset`, `gaussian_kde_2d`,
//!   `kernel_density` and `bandwidth_rules`;
//! - 1.4e-13 for `F` on `f_pdf`, `f_cdf`, `f_sf` and `f_ppf`, and 5.1e-14 for the quantiles of Student's t on `t_ppf`
//!   and `t_isf`;
//! - 5.2e-14 for the log-rank tests on `logrank`, 6.0e-13 for `dagostino_k2` on `normaltest`, 1.4e-14 for the
//!   two-sample Kolmogorov-Smirnov tests on `ks_2samp`, 7.5e-15 for the other tests on `kruskal`,
//!   `friedmanchisquare`, `chi2_contingency_g` and `gamma_sf`;
//! - 1.0e-15 for the correlations with other names on `pearsonr`, `pearsonr_offset`, `spearmanr` and `partial_corr`.
//!
//! Off the grid: the section "Fix" of each finding. Student's t is within 1.9e-13 for up to 1e9
//! degrees of freedom and tails down to 1e-290. Speed: `linregress` and the p-value of
//! `pearsonr` cost more than in the release (19 instead of 1.8 microseconds for 1,000 pairs, and 19
//! instead of 12); `kendalltau` and `pearson_r` cost less from 100 pairs up, and Student's t always. The
//! tests take 0.7 to 3 times as long as in the release, but for `tukey_hsd`: about 0.1 ms for each pair
//! of groups. The densities take up to 5 times as long (at most 0.3 microseconds), the tails of the beta distribution 2 to
//! 6 times and its quantiles 0.3 to 0.7 times; a quantile of the chi-square distribution takes 1 to 4 microseconds
//! instead of 0.07. `skew` and `kurtosis` take 5 to 6 times as long (2.9 microseconds for 100 values),
//! `normalize_inplace` 2 to 3 times, the quantiles 0.3 to 1.1 times and the densities 0.5 to 1.5 times. The F
//! distribution takes 2 to 3 times as long (at most 0.8 microseconds) and its quantiles a quarter of the time, those of
//! Student's t 2.3 times, the Friedman tests 3 times and the other tests of the sixth patch 0.6 to 1.1 times; the
//! correlations of the seventh 0.2 to 1.2 times.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::doc_overindented_list_items,
    clippy::excessive_precision,
    clippy::float_cmp,
    clippy::manual_clamp,
    clippy::manual_range_contains,
    clippy::needless_range_loop,
    clippy::type_complexity
)]

mod centered;
/// The tests of conditional independence.
pub mod causal {
    pub mod conditional_independence;
}
pub mod contingency;
pub mod correlation;
mod correlation_parallel_enhanced;
mod correlation_simd;
mod correlation_simd_enhanced;
mod descriptive;
mod dispersion;
mod dispersion_simd;
/// The distributions of scirs2-stats.
pub mod distributions {
    pub mod beta;
    pub mod chi_square;
    pub mod f;
    pub mod gamma;
    /// The multivariate distributions.
    pub mod multivariate {
        pub mod normal;
    }
    pub mod student_t;
}
mod incomplete_beta;
mod incomplete_gamma;
pub mod kde;
mod memory_efficient;
pub mod mixture_models;
pub mod nonparametric;
/// Panel data.
pub mod panel {
    pub mod random_effects;
}
mod parallel_simd_stats;
mod quantile_simd;
/// The regressions of scirs2-stats.
pub mod regression {
    pub mod linear;
}
mod simd_enhanced_advanced;
pub mod simd_enhanced_core;
pub mod spectral_density;
pub mod survival;
pub mod tests;
pub mod traits;

pub use correlation_parallel_enhanced::{corrcoef_parallel_enhanced, pearson_r_simd_enhanced};
pub use correlation_simd::pearson_r_simd;
pub use correlation_simd_enhanced::{
    partial_correlation_simd, simd_pearson_correlation_matrix, simd_spearman_correlation_batch,
    spearman_r_simd,
};
pub use descriptive::{kurtosis, skew};
pub use dispersion::iqr;
pub use dispersion_simd::iqr_simd;
pub use memory_efficient::normalize_inplace;
pub use parallel_simd_stats::corrcoef_parallel_simd;
pub use quantile_simd::{quantile_simd, quickselect_simd};
pub use simd_enhanced_advanced::corrcoef_matrix_simd;

// The paths by which the copies name what the patches leave as it is.
use scirs2_stats::{error, error_standardization};
