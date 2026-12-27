//! Items of statrs 0.19.1 with the fix in `fixes/statrs/` applied
//! (`0001-Fix-wrong-answers-in-special-functions-distributions.patch`, one
//! patch in seventeen parts; parts 1 to 7 were patches 0001 to 0006 of a series until part 79 of the
//! project, kept in git history at `07120f4`, and part N below was patch 000N, as some
//! comments still call it; parts 8 and 9 were patches 0002 and 0003 on top of the
//! first until part 123, at `508c000`, and part 10 is what part 123 added, parts 11 and 12 what part 126 added, parts 13 to 15 what part 127 added, parts 16 and 17 what part 128 added), so the
//! harness can verify them before they are offered upstream. Root causes and
//! evidence: `findings/004-statrs-erfc.md`, `findings/009-statrs-normal.md`,
//! `findings/010-statrs-students-t.md`, `findings/011-statrs-students-t-inverse-cdf.md`, `findings/012-statrs-gamma-cdf.md`,
//! `findings/013-statrs-gamma-inverse-cdf.md`, `findings/019-statrs-beta-cdf.md`, `findings/020-statrs-beta-inverse-cdf.md`, `findings/021-statrs-fisher-snedecor-cdf.md`, `findings/022-statrs-fisher-snedecor-inverse-cdf.md`, `findings/024-statrs-inverse-gamma-cdf.md`,
//! `findings/026-statrs-ttest-onesample.md`, `findings/027-statrs-chisquare.md`,
//! `findings/031-statrs-digamma.md`, `findings/032-statrs-gamma-lr-zero.md`,
//! `findings/035-statrs-chi-cdf.md`, `findings/039-statrs-log-normal.md` and
//! `findings/050-statrs-mannwhitneyu.md`, `findings/066-statrs-poisson-inverse-cdf.md`,
//! `findings/067-statrs-binomial.md` and
//! `findings/070-statrs-negative-binomial.md`; for part 8
//! `findings/084-statrs-logistic.md`, `findings/115-statrs-ln-beta.md`,
//! `findings/139-statrs-beta.md`, `findings/142-statrs-logit-near-half.md`,
//! `findings/150-statrs-ln-gamma-subnormal.md` and
//! `findings/153-statrs-binomial.md`; for part 9
//! `findings/082-statrs-chi-squared-pdf.md`, `findings/083-statrs-students-t-pdf.md`,
//! `findings/162-statrs-gamma-ln-pdf.md`, `findings/163-statrs-students-t-pdf-digits.md`
//! and `findings/164-statrs-beta-pdf.md`; for part 10 `findings/102-statrs-online-skewness.md`,
//! `findings/118-statrs-geometric-mean.md`, `findings/137-statrs-multivariate-normal-ln-pdf.md`,
//! `findings/211-statrs-multivariate-normal-three-variables.md` and
//! `findings/212-statrs-students-t-variance.md`; for part 11 findings 023, 025, 036 to 038,
//! 040 to 049, 073 to 076 and 117 (`findings/NNN-statrs-*.md`), the rest of 035, and 079; for
//! part 12 findings 279 to 286; for part 13 findings 052, 065, 068, 069, 071, 072, 077, 078, 080,
//! 081 and the rest of 070; for part 16 findings 003, 028 to 030, 051, 053 to 055 and 241; for part 17
//! findings 290 to 301.
//!
//! Part 1 changes `erf_impl`'s interval constants (`erf` and `erfc`),
//! `digamma`, the p-values of `ttest_onesample`, `chisquare` and
//! `mannwhitneyu`, and the exact tail of `mannwhitneyu`. Part 2 rewrites
//! the regularized incomplete gamma functions `gamma_lr` and `gamma_ur` (and
//! their `checked_` forms) and accepts x = 0 and x = +inf. Part 3
//! rewrites the regularized incomplete beta function `beta_reg` (and
//! `checked_beta_reg`): the prefactor, no cut-off next to x = 1 and no
//! 140-step cap. Part 4 adds the crate-private `beta_reg_xy`, which
//! takes x and 1 - x separately and returns both tails, Temme's uniform
//! expansion (BASYM) for both shapes large, and `beta_reg_small_x` and
//! `beta_reg_xy_whole_b`; it changes the `cdf` and `sf` of `Beta` (only
//! `sf`), `StudentsT`, `FisherSnedecor`, `Binomial` and `NegativeBinomial`
//! to give `beta_reg` both arguments unrounded. Part 5 gives `Gamma`
//! (and through it `ChiSquared` and `Erlang`) an `inverse_cdf` of its own,
//! the crate-private `gamma_lr_inv` (a safeguarded Newton iteration on
//! ln P or ln Q from a Wilson-Hilferty or tail start), splits `gamma_series`
//! into `gamma_series_sum` and the prefactor `gamma_power_terms` (with its
//! log `gamma_power_terms_ln`), and replaces the default
//! `DiscreteCDF::inverse_cdf`: an overflow-free bracket and bisection
//! (`integral_quantile`, `integral_search`) on the cdf whose answer above
//! the median must also satisfy `sf(k) <= 1 - p < sf(k - 1)`, else the
//! search runs again on `sf`. Part 6 replaces `inv_beta_reg` with a
//! bounded, bracketed Newton iteration on the logarithm of the smaller tail
//! in s = ln(x / (1 - x)) (the crate-private `inv_beta_reg_odds`, which
//! returns x, 1 - x and s, with `inv_beta_reg_lower` and the start
//! `inv_beta_reg_start`), and has `StudentsT::inverse_cdf` and
//! `FisherSnedecor::inverse_cdf` build their answers from x, 1 - x and s
//! without cancellation (the normal quantile for infinite degrees of
//! freedom). Part 7 gives `Binomial` a `pmf` and `ln_pmf` in Loader's
//! saddle-point form (the crate-private `ln_pmf_split`, with the Stirling
//! remainder `stirling_remainder`, the deviance `deviance` and `two_sum` in
//! `distribution::internal`); `Bernoulli`'s `pmf` and `ln_pmf` call them.
//! This crate also copies `Binomial::p`, which
//! the checks use.
//!
//! Part 8 gives `beta` and `ln_beta` (and their `checked_` forms)
//! the prefactor of part 3 instead of a difference of log-gammas (the
//! private `ln_beta_unchecked`, `ln_beta_near_one` and `beta_factors`), forms
//! `binomial` in integers below 2^53 and from `beta_factors` above, and
//! changes `logistic` below -705, `logit` for p in [1/4, 3/4] and
//! `ln_gamma` for subnormal x. `Hypergeometric::pmf` is 0 above its support,
//! because its coefficients overflow now where they should; its `ln_pmf` is
//! unchanged. Every other function that calls these gets their new values.
//!
//! Part 9 gives `Gamma` (and through it `ChiSquared` and `Erlang`),
//! `StudentsT` and `Beta` a new `pdf` and `ln_pdf`: a factor and an exponent
//! (the private `SplitDensity` of `distribution::internal`) that no large
//! terms cancel in, from the deviance of part 7 for real arguments
//! (`real_deviance`, `product_deviance`) or from the patched `beta`.
//! `StudentsT` takes the normal density (`pdf_unchecked` and
//! `ln_pdf_unchecked`, unchanged) only for infinite degrees of freedom.
//!
//! Part 10 gives `MultivariateNormal` its `pdf` and `ln_pdf` from the Cholesky
//! factor (the private `density_split`, `density_normalization` and
//! `split_exponent`), which `MultivariateStudent` takes for infinite degrees of freedom;
//! `StudentsT` a `variance` whose steps do not overflow and a `std_dev` of its own;
//! `geometric_mean` a compensated sum; and `OnlineMoments` of order 3 a
//! `skewness` from sums of powers in twice the working precision (the private
//! `PowerSums`). Copied unchanged beside them: the constructors of the two
//! multivariate distributions, `StudentsT`'s `mean` and `skewness`, and the `mean` and `variance` of `OnlineMoments<3>`.
//!
//! Part 11 rewrites the `cdf`, `sf` and `inverse_cdf` of `Exp` (only `cdf`), `Weibull`, `Pareto`,
//! `Gumbel`, `Laplace`, `Cauchy`, `Levy`, `Triangular` and `Uniform`: from (x - location) / scale in two
//! doubles (`standardize`), from (x / scale)^shape and its inverse with the rounding errors put
//! back (`quotient_power`, `scaled_root`), and without a difference that cancels or a step that leaves
//! the range of `f64` where the result does not. `InverseGamma` and `Chi` take their
//! quantiles from `gamma_tail_inv` of part 5, which also takes the logarithm of a subnormal upper tail now, and
//! `Chi::cdf` with one degree of freedom starts with the first term of its series. The default
//! `ContinuousCDF::inverse_cdf` bisects in the logarithm of x and then in x (`real_quantile`), and refuses
//! a p outside [0, 1]; `Dirac` takes it. The constructors, `min` and `max` of these distributions
//! are copied unchanged.
//!
//! Part 12 gives `Exp`, `InverseGamma`, `Chi`, `FisherSnedecor`, `Dirichlet` and
//! `MultivariateStudent` a new `pdf` and `ln_pdf` in the form of part 9: `InverseGamma` and `Chi` from
//! the density of a gamma variable (the private `gamma_power_split`), `FisherSnedecor` and `Dirichlet`
//! from the binomial and multinomial probability, `MultivariateStudent` from the Cholesky factor and a
//! product in place of two gamma functions (`gamma_ratio`, `ln_1p_square`). It gives
//! `MultivariateStudent` a `variance` that neither overflows nor is NaN for infinite degrees of
//! freedom, and `harmonic_mean` a compensated, scaled sum. `Dirichlet`'s constructors are copied unchanged.
//!
//! Part 13 gives `Poisson`, `Geometric`, `NegativeBinomial`, `Hypergeometric`, `DiscreteUniform`,
//! `Categorical` and `Multinomial` a new `pmf` and `ln_pmf`: the form of part 7 with the counts and their
//! means in two doubles (the private `count_deviance`, `split_count` and `stirling_term` of
//! `distribution::internal`), for the hypergeometric distribution from the four counts of the 2 x 2 table
//! (`Table`). `Hypergeometric` gets a `cdf` and `sf` that sum from x away from the mode, `Categorical`
//! an `sf` and `inverse_cdf` from stored upper sums, and `Empirical` an `inverse_cdf` that returns data
//! points. The weights of `Categorical` and `Multinomial` are scaled where their sum overflows
//! (`total_weight`, `weight_ratio`). `DiscreteCDF::try_inverse_cdf` is new: the quantile, or an
//! `InverseCdfError` where `inverse_cdf` saturates or panics (finding 069). `InverseCdfError` is this
//! crate's own copy of statrs's enum, with the new variant. The constructors, `min` and `max`, the cdf and
//! sf of `Geometric` and `Empirical`, and `Empirical::add` and `remove` are copied unchanged.
//!
//! Part 17 rewrites `pdf` and `ln_pdf` of `Weibull`, `Pareto`, `Gumbel`, `Laplace`, `Cauchy`, `Levy`,
//! `Triangular` and `Uniform` (quotients in place of powers and squares that leave the range of `f64`,
//! and exponents kept apart from their factors), `Dirichlet`'s covariances (shares of the sum),
//! `Hypergeometric::mode` and the mean, variance and mode of `DiscreteUniform` (whole numbers of 128
//! bits), and gives `NegativeBinomial` with r = 0 a cdf and sf.
//!
//! Part 16 rewrites `gamma` and `ln_gamma` (Stirling's series, the Taylor series at 2 and the
//! reflection formula with an exact argument), and the tests `f_oneway` (sums of squared deviations
//! in two doubles), `skewtest` (the skewness of part 10, and 0 for a symmetric sample),
//! `fishers_exact` (both tails summed, a tie window of 1e-14), `ks_onesample` and `ks_twosample` (sums
//! of the tail itself, no overflow) and `anderson_darling` (from the new `ContinuousCDF::ln_cdf` and
//! `ln_sf`, which `Exp` and `Normal` have in a form of their own). `kde_pdf` and `knn_pdf` are upstream's but for
//! the bandwidth, which is a distance now. The enums of the Kolmogorov-Smirnov methods are copies, because a
//! `match` on statrs's own needs an arm for methods to come.
//!
//! `Normal`,
//! `LogNormal` (their `new`, `cdf`, `sf`, `min` and `max`, and `Normal`'s
//! `standard`, `default`, `cdf_unchecked` and `sf_unchecked`), `Gamma`,
//! `ChiSquared`, `Erlang`, `InverseGamma`, `Chi`, `Poisson`, the other
//! copied items of `Beta`, `StudentsT`, `FisherSnedecor`, `Binomial` and
//! `NegativeBinomial` (their `new`, `cdf`, `sf`, `min` and `max`, and `Chi`'s
//! `freedom`), `Bernoulli` (its
//! `new`, `cdf`, `sf`, `min` and `max`, which call the copied
//! `Binomial`), the `new`, `min` and `max` of `Hypergeometric` and `DiscreteUniform`, `Beta`'s `inverse_cdf` and `try_inverse_cdf`, the
//! `DiscreteCDF` trait's `cdf` and `sf` are
//! unchanged upstream code, copied because they call a patched function or
//! distribution or because part 5 changes the trait's default. The
//! module paths follow statrs's. Their other methods are not copied; the
//! distributions without an `inverse_cdf` of their own here use the default of
//! this crate's `ContinuousCDF` or `DiscreteCDF`. `GammaFuncError`, `BetaFuncError` and the
//! distributions' error types are statrs's own. `ttest_onesample` uses the
//! copied `StudentsT`, as the patched statrs does.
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
//! puruspe fix in `fixes/puruspe/`, also written here. `beta_reg` is written
//! from DiDonato and Morris, ACM TOMS 18 (1992) 360-373 (the prefactor
//! BRCOMP, R(a) R(b) / R(a + b) exp(-(a g(d / a) + b g(-d / b))), and the
//! sums BGRAT and BUP, DLMF 8.17.20) and Temme, Special Functions (1996),
//! 11.3, with the series DLMF 8.17.8 and the continued fraction DLMF 8.17.22
//! (modified Lentz, DLMF 3.10; Thompson and Barnett, J. Comput. Phys. 64
//! (1986) 490-509), again as in the puruspe fix; part 4's BASYM is
//! Temme's expansion (Temme, Special Functions (1996), 11.3.3; SIAM J. Math.
//! Anal. 18 (1987) 1638-1663; DLMF 8.18(ii); DiDonato and Morris's BASYM),
//! with its coefficients from the Lagrange-Buermann inversion (DLMF 1.10.13),
//! and the shape step of `beta_reg_xy_whole_b` is DLMF 8.17.21. Part
//! 5's gamma quantile follows DiDonato and Morris, ACM TOMS 12 (1986)
//! 377-393 (the inversion by Newton steps on the incomplete gamma ratio),
//! with the Wilson-Hilferty start (A&S 26.4.17, the normal quantile
//! approximation A&S 26.2.22) and the small-shape tail starts from the
//! series DLMF 8.7.1 and the asymptotic DLMF 8.11.2; it is the solver of the
//! puruspe fix (Milestone 5, part 59), written again here. Part 6's
//! beta quantile follows DiDonato and Morris, ACM TOMS 18 (1992) 360-373
//! (matching the smaller tail), with Newton steps on ln I in the log-odds
//! and the closed form x = (p a B(a, b))^(1/a) where (a + b) x <= 1e-17
//! (from the series DLMF 8.17.8), for x or 1 - x whichever tail p is, with
//! ln(a B(a, b)) for a <= 1/2 from ln Gamma(1 + a) (DLMF 5.7.3) and
//! Stirling's formula for ln Gamma(b) - ln Gamma(b + a) after shifting b
//! (DLMF 5.11.1, 5.5.1); it is the method of the puruspe fix's
//! `invbetai` (part 59), written again here. Its start is upstream's
//! AS 64 / AS 109 code (Majumder and Bhattacharjee, Applied Statistics 22
//! (1973); Cran, Martin and Thomas, Applied Statistics 26 (1977)), which
//! statrs took from the `special` crate (MIT, notice kept in the source),
//! computed in the log-odds. Part 7's binomial pmf is written from C.
//! Loader, "Fast and Accurate Computation of Binomial Probabilities" (2000):
//! the Stirling remainder from an mpmath table to 15 and DLMF 5.11.1 above,
//! the deviance from the series of DLMF 4.6.4 where its arguments are
//! close, and Knuth's two-sum (TAOCP vol. 2, 4.2.2) to carry the sums in two
//! doubles; not from R's `dbinom` (GPL). The discrete
//! search is written from the definition of the quantile. Part 8's
//! `beta` is DiDonato and Morris's BRCOMP at x = a / (a + b) (as part 3),
//! `ln_beta` also has the series DLMF 5.7.3 and Stirling's formula DLMF 5.11.1,
//! and `binomial` is DLMF 1.2.1 and 5.12.1. Part 9's gamma and
//! beta densities are Loader's saddle-point form again (the paper of 2000, for
//! real arguments), not R's `dgamma` and `dbeta` (GPL), and Student's t has its
//! constant from DLMF 5.12.1. Part 10's multivariate normal density is its definition, with the
//! determinant and the quadratic form from the Cholesky factor (Higham, "Accuracy and Stability of
//! Numerical Algorithms", 2002, chapters 8 and 10); its compensated sums are Knuth's two-sum and
//! Neumaier's sum (ZAMM 54 (1974) 39-51), and the skewness is written from the definition of the
//! central moments. Part 11 is written from the definitions of the distributions and identities of
//! elementary functions, with Knuth's two-sum and fused multiply-adds for the rounding errors. Part 12's
//! densities are Loader's form once more, from the paper, with DLMF 5.5.1 and 5.12.1 for the
//! ratio of gamma functions. Part 13's probabilities are Loader's form for each count (the paper of
//! 2000), not R's `dpois`, `dnbinom` and `dhyper` (GPL); its sums and quantiles are written from the
//! definitions. Part 16's gamma functions are DLMF 5.5.3, 5.7.3, 5.11.1 and 5.11.3; its exact
//! Kolmogorov-Smirnov p-values are the sum of Birnbaum and Tingey (Ann. Math. Statist. 22 (1951)
//! 592-596) and a sum over the first exit from the band (after Durbin, "Distribution Theory for Tests
//! Based on the Sample Distribution Function", 1973), its limit distribution DLMF 20.7.32, the
//! logarithm of the normal tail DLMF 7.12.1. Part 17 is written from the definitions of the
//! distributions. No code is copied from
//! any other library. The
//! `prec` module is glue written here, not copied. `scripts/check_fixes.py`
//! (CI) checks that the copies equal the patched upstream source, so the
//! code tested here is the code in the patch.
//!
//! **Verified accuracy** (relative error against mpmath; reports in
//! `reports/statrs-fix-0.1.0.md`): no reference point is crate wrong except
//! the discrete quantiles at q = 5e-324 (21 points, finding
//! 066: a cdf rounded to doubles reaches 5e-324 where the true cdf is
//! still at 2.5e-324, so no search on a double cdf can place them) and `inverse_cdf` at
//! q = 1 (77 points, finding 069: the true quantile is infinite, and `try_inverse_cdf` says so; the exact lists are in
//! `crates/check-statrs-fix/src/expected.rs`).
//! Worst errors: `erf` 2.2e-16, `erfc` 3.8e-16, `digamma` 7.8e-15, `Normal`
//! cdf and sf 2.3e-13 (the rounding of the scaled argument near |x| = 37),
//! `LogNormal` cdf and sf 1.2e-13, `ttest_onesample` 1.7e-12, `chisquare`
//! 1.6e-13, `skewtest` 5.8e-15, `mannwhitneyu` 2.6e-15, `gamma_lr` 7.7e-14,
//! `gamma_ur` and `Gamma`, `ChiSquared` and `Erlang` cdf and sf 1.6e-13,
//! `InverseGamma` cdf and sf 2.7e-13 (rounding 1/x costs up to 3.4e-13),
//! `Chi` cdf and sf below 2e-13, `Poisson` cdf and sf 1.2e-13, `beta_reg`
//! 1.1e-13 for shapes to 1e4, 3.0e-13 for shapes from 3001 to 1e5 and 1.5e-14
//! at the switch point, `Beta` cdf and sf 1.1e-13, `StudentsT` cdf and sf
//! 6.6e-14, `FisherSnedecor` cdf 1.2e-13 and sf 3.7e-13, `Binomial` cdf
//! 2.7e-13 and sf 1.1e-13, `NegativeBinomial` cdf and sf 2.3e-13, `Binomial` pmf 5.3e-14 and
//! ln_pmf 2.3e-16 (off the grid 1.9e-13 in the far tail, finding 067,
//! "Fix"), `Bernoulli` pmf 2.4e-14 and ln_pmf 1.4e-16, the
//! `Gamma`, `ChiSquared` and `Erlang` quantiles 6.6e-14 (432 points; off
//! the grid see finding 013, "Fix"), the `Beta` quantile 7.9e-14 (1620
//! points), the `StudentsT` quantile 7.5e-14 (513 points), the
//! `FisherSnedecor` quantile 5.8e-14 (1620 points), and every discrete
//! quantile that is
//! not listed exact, `beta` 2.1e-15, `ln_beta` 7.6e-14 where ln B is 0.0024
//! and 9.9e-15 elsewhere, `binomial` 6.0e-16, `logistic` 2.2e-16, `logit`
//! 2.6e-16, `gamma` 6.1e-16, `ln_gamma` 3.5e-16, `Gamma::pdf` and `Erlang::pdf` 6.6e-14, `ChiSquared::pdf` 1.5e-13,
//! `StudentsT::pdf` 7.1e-14 and `ln_pdf` 1.3e-15, `Beta::pdf` 5.3e-14, the unchanged
//! normal density 5.6e-14, `MultivariateNormal::ln_pdf` 2.7e-16, and 1.6e-12 for correlations of
//! 1 - 1e-5 and 1 - 1e-6, the moments of `StudentsT` 4.0e-16, `geometric_mean` 1.5e-14, and
//! 1.4e-13 for values near the ends of the range, `OnlineMoments::<3>::skewness` 2.5e-16, the cdf of `Weibull` 2.2e-16 and its sf 5.4e-14,
//! the cdf of `Gumbel` 4.8e-14 and of `Levy` 5.5e-14, the quantiles of `InverseGamma` 1.3e-13 and `Chi` 2.3e-14, and every
//! other cdf, sf and quantile of part 11 1.1e-15 (off the grid 1.6e-14, except `Weibull`'s sf and quantile: findings 037 and 038, "Fix"),
//! `Exp::pdf` 4.4e-16, `InverseGamma::pdf` 6.6e-14, `Chi::pdf` 1.1e-13, `FisherSnedecor::pdf` 7.3e-14,
//! `Dirichlet::ln_pdf` 7.3e-15, `MultivariateStudent::ln_pdf` 6.8e-16 and `variance` 2.0e-16, and
//! `harmonic_mean` 2.4e-16 (off the grid: findings 279 to 286, "Fix"), the pmf of
//! `Poisson` 1.1e-13, `Geometric` 4.6e-14, `NegativeBinomial` 4.8e-14, `Hypergeometric` 4.6e-14 and `Multinomial`
//! 4.4e-14, their `ln_pmf` 1.8e-15 (`Hypergeometric`) and at most 5.2e-16, the cdf and sf of `Hypergeometric`
//! 2.2e-14 and 2.5e-14, `Geometric::sf` 6.8e-14 and its cdf 2.2e-16, all of `DiscreteUniform` and `Categorical` at most 2.2e-16 and
//! `Empirical` exact (off the grid: findings 052 to 081, "Fix"; worst 1.2e-13), `ln_binomial` 2.9e-16 and `multinomial`
//! 2.2e-15 (off the grid: findings 287 and 288, "Fix"), `ranks` exact (finding 089), `f_oneway` 6.3e-14,
//! `fishers_exact` 1.4e-14, `ks_onesample` and `ks_twosample` 1.5e-14, `anderson_darling` 2.0e-13, `Normal::ln_cdf` and
//! `ln_sf` 2.3e-13, `kde_pdf` 4.0e-16 and `knn_pdf` 2.3e-16 (off the grid: the "Fix" sections of the
//! findings of part 16), the densities of `Weibull` 5.4e-14, `Pareto` 2.3e-14, `Gumbel` 3.0e-14 and at most
//! 4.8e-16 for `Laplace`, `Cauchy`, `Levy`, `Triangular` and `Uniform` (up to 9e-14 below the smallest
//! normal number), their `ln_pdf` 4.8e-15 (`Weibull`), 1.2e-15 (`Gumbel`) and at most 4.7e-16,
//! `Dirichlet::variance` 3.2e-16, the moments of `DiscreteUniform` 1.7e-16 and the modes exact. Shapes
//! above 1e5 are checked off the grid only (finding 019, "Fix": 1.9e-13 on
//! 400 random points to 3.2e6). CI keeps
//! each below the bound in `crates/check-statrs-fix/src/verify.rs`.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(clippy::float_cmp, clippy::excessive_precision)]

pub mod density;
pub mod distribution;
pub mod function;
mod prec;
pub mod statistics;
pub mod stats_tests;

// The copies name it by this path.
pub(crate) use statrs::consts;
