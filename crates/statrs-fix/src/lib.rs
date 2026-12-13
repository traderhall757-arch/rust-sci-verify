//! Items of statrs 0.19.1 with the fixes in `fixes/statrs/` applied in order
//! (`0001-Fix-erfc-digamma-near-its-root-test-p-values-and-Man.patch`, then
//! `0002-Fix-incomplete-gamma-accuracy-for-large-shape-and-ac.patch`), so the
//! harness can verify them before they are offered upstream. Root causes and
//! evidence: `findings/004-statrs-erfc.md`, `findings/009-statrs-normal.md`,
//! `findings/012-statrs-gamma-cdf.md`, `findings/024-statrs-inverse-gamma-cdf.md`,
//! `findings/026-statrs-ttest-onesample.md`, `findings/027-statrs-chisquare.md`,
//! `findings/031-statrs-digamma.md`, `findings/032-statrs-gamma-lr-zero.md`,
//! `findings/035-statrs-chi-cdf.md`, `findings/039-statrs-log-normal.md` and
//! `findings/050-statrs-mannwhitneyu.md`.
//!
//! Patch 0001 changes `erf_impl`'s interval constants (`erf` and `erfc`),
//! `digamma`, the p-values of `ttest_onesample`, `chisquare` and
//! `mannwhitneyu`, and the exact tail of `mannwhitneyu`. Patch 0002 rewrites
//! the regularized incomplete gamma functions `gamma_lr` and `gamma_ur` (and
//! their `checked_` forms) and accepts x = 0 and x = +inf. `Normal`,
//! `LogNormal` (their `new`, `cdf`, `sf`, `min` and `max`, and `Normal`'s
//! `standard`, `default`, `cdf_unchecked` and `sf_unchecked`), `Gamma`,
//! `ChiSquared`, `Erlang`, `InverseGamma`, `Chi` and `Poisson` (their `new`,
//! `cdf`, `sf`, `min` and `max`, and `Chi`'s `freedom`) and `skewtest` are
//! unchanged upstream code, copied because they call a patched function or
//! distribution. The module paths follow statrs's. Their other methods are
//! not copied; `inverse_cdf` is the `ContinuousCDF` or `DiscreteCDF` trait's
//! default here, not statrs's. `GammaFuncError` is statrs's own type.
//!
//! **Source and license.** The items listed in `Cargo.toml` under
//! `[package.metadata.rsv.fix]` are copied verbatim from statrs 0.19.1
//! (<https://github.com/statrs-dev/statrs>, the crates.io source) after
//! applying the patch. statrs is MIT, Copyright (c) 2016 Michael Ma; its
//! license text is in `LICENSE-MIT-statrs`. `erf_impl` follows Boost.Math's
//! `erf_imp` (Boost Software License 1.0), and the patch takes each
//! interval's constant as the float Boost stores. `digamma` is Algorithm
//! AS 103 (Bernardo, Applied Statistics 25 (1976) 315-317) as upstream; the
//! patch adds the Taylor series around its positive root from DLMF 5.15.1,
//! with coefficients computed by mpmath, and reduces the argument of the
//! cotangent in the reflection formula DLMF 5.5.4. The p-values use the
//! distributions' `sf`, and the exact Mann-Whitney tail counts P(U >= u),
//! from the definitions. `gamma_lr` and `gamma_ur` are written from the
//! formulas of DiDonato and Morris, ACM TOMS 12 (1986) 377-393 (the prefactor
//! R(a) exp(-a g((x - a) / a)) and the small-shape split of Q) and Temme,
//! SIAM J. Math. Anal. 10 (1979) 757-766 (the uniform expansion,
//! DLMF 8.12.3-8.12.10, coefficients computed by mpmath), with the series
//! DLMF 8.7.1, the continued fraction DLMF 8.9.2 (modified Lentz, DLMF 3.10)
//! and ln Gamma from DLMF 5.7.3, 5.5.1 and 5.11.1; it is the method of the
//! puruspe fix in `fixes/puruspe/`, also written here. No code is copied from
//! any other library. The
//! `prec` module is glue written here, not copied. `scripts/check_fixes.py`
//! (CI) checks that the copies equal the patched upstream source, so the
//! code tested here is the code in the patch.
//!
//! **Verified accuracy** (relative error against mpmath; reports in
//! `reports/statrs-fix-0.1.0.md`): no reference point is crate wrong except
//! the 49 `skewtest` points of finding 029 and 3 `Chi::cdf` points of
//! finding 035, which the patches do not touch.
//! Worst errors: `erf` 2.2e-16, `erfc` 3.8e-16, `digamma` 7.8e-15, `Normal`
//! cdf and sf 2.3e-13 (the rounding of the scaled argument near |x| = 37),
//! `LogNormal` cdf and sf 1.2e-13, `ttest_onesample` 1.7e-12, `chisquare`
//! 1.6e-13, `skewtest` 9.7e-13, `mannwhitneyu` 2.6e-15, `gamma_lr` 7.7e-14,
//! `gamma_ur` and `Gamma`, `ChiSquared` and `Erlang` cdf and sf 1.6e-13,
//! `InverseGamma` cdf and sf 2.7e-13 (rounding 1/x costs up to 3.4e-13),
//! `Chi` cdf and sf below 2e-13 and `Poisson` cdf and sf 1.2e-13. CI keeps
//! each below the bound in `crates/check-statrs-fix/src/verify.rs`.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(clippy::float_cmp, clippy::excessive_precision)]

pub mod distribution;
pub mod function;
mod prec;
pub mod stats_tests;
