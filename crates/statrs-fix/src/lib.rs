//! Items of statrs 0.19.1 with the fix in
//! `fixes/statrs/0001-Fix-erfc-digamma-near-its-root-test-p-values-and-Man.patch`
//! applied, so the harness can verify it before it is offered upstream.
//! Root causes and evidence: `findings/004-statrs-erfc.md`,
//! `findings/009-statrs-normal.md`, `findings/026-statrs-ttest-onesample.md`,
//! `findings/027-statrs-chisquare.md`, `findings/031-statrs-digamma.md`,
//! `findings/039-statrs-log-normal.md` and
//! `findings/050-statrs-mannwhitneyu.md`.
//!
//! The patch changes `erf_impl`'s interval constants (`erf` and `erfc`),
//! `digamma`, the p-values of `ttest_onesample`, `chisquare` and
//! `mannwhitneyu`, and the exact tail of `mannwhitneyu`. `Normal`,
//! `LogNormal` (their `new`, `cdf`, `sf`, `min` and `max`, and `Normal`'s
//! `standard`, `default`, `cdf_unchecked` and `sf_unchecked`) and
//! `skewtest` are unchanged upstream code, copied because they call the
//! patched `erfc` or `Normal`. The module paths follow statrs's. Their other
//! methods are not copied; `inverse_cdf` is the `ContinuousCDF` trait's
//! default here, not statrs's.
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
//! from the definitions. No code is copied from any other library. The
//! `prec` module is glue written here, not copied. `scripts/check_fixes.py`
//! (CI) checks that the copies equal the patched upstream source, so the
//! code tested here is the code in the patch.
//!
//! **Verified accuracy** (relative error against mpmath; reports in
//! `reports/statrs-fix-0.1.0.md`): no reference point is crate wrong except
//! the 49 `skewtest` points of finding 029, which this patch does not touch.
//! Worst errors: `erf` 2.2e-16, `erfc` 3.8e-16, `digamma` 7.8e-15, `Normal`
//! cdf and sf 2.3e-13 (the rounding of the scaled argument near |x| = 37),
//! `LogNormal` cdf and sf 1.2e-13, `ttest_onesample` 1.7e-12, `chisquare`
//! 1.8e-13, `skewtest` 9.7e-13, `mannwhitneyu` 2.6e-15. CI keeps each below
//! the bound in `crates/check-statrs-fix/src/verify.rs`.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(clippy::float_cmp, clippy::excessive_precision)]

pub mod distribution;
pub mod function;
mod prec;
pub mod stats_tests;
