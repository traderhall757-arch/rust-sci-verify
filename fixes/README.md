# Fixes

Fixes for bugs in target crates, ready to offer upstream. **None is submitted**
unless the owner approves that specific submission (CLAUDE.md rule 8).

Each fix has two parts that CI keeps identical:

- `fixes/<crate>/NNNN-*.patch`: a `git format-patch` against the pinned
  release, with a regression test in the upstream crate's own style. Apply it
  with `git am` in a clone of the upstream repository.
- `crates/<crate>-fix`: the patched items copied verbatim, verified by the
  harness against the reference data like any target crate (report in
  `reports/<crate>-fix-<version>.md`).

`scripts/check_fixes.py --run-tests` (CI `guardrails` job) applies the patches
of each fix crate, in order, to the pinned upstream source, checks that the copied items match it character
for character, and runs the patched crate's own test suite.

| Fix | Findings | Upstream base | Status |
|---|---|---|---|
| [puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch](puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch) | [001](../findings/001-puruspe-betai.md) (`betai`), [033](../findings/033-puruspe-ln-gamma.md) (`ln_gamma`), [002](../findings/002-puruspe-gammp.md) and [034](../findings/034-puruspe-gammq.md) (`gammp`, `gammq`), [056](../findings/056-puruspe-invgammp.md) (`invgammp`), [057](../findings/057-puruspe-invbetai.md) (`invbetai`) | puruspe 0.4.4 = `main` at `f3eb94b` | revised (Milestone 5, part 60): one patch in place of the series of five from parts 56 to 59 (in git history, commit `ab6e5b7`), with the `betai` rounding for one small parameter and `gammq` for small a also fixed; every reference point of the six functions passes. Held: nothing is submitted until the project is finished and tested |
| [statrs/0001-Fix-erfc-digamma-near-its-root-test-p-values-and-Man.patch](statrs/0001-Fix-erfc-digamma-near-its-root-test-p-values-and-Man.patch) | [004](../findings/004-statrs-erfc.md) (`erfc` constants), [009](../findings/009-statrs-normal.md) and [039](../findings/039-statrs-log-normal.md) (`Normal`, `LogNormal` through `erfc`), [026](../findings/026-statrs-ttest-onesample.md), [027](../findings/027-statrs-chisquare.md) and [050](../findings/050-statrs-mannwhitneyu.md) (test p-values, Mann-Whitney exact tail), [031](../findings/031-statrs-digamma.md) (`digamma`) | statrs 0.19.1 (crates.io source) | Milestone 7, part 73: the first of the series of the statrs patch (`docs/statrs-patch-proposal.md`); clears 1,697 reference points. Held: nothing is submitted until the project is finished and tested |
| [statrs/0002-Fix-incomplete-gamma-accuracy-for-large-shape-and-ac.patch](statrs/0002-Fix-incomplete-gamma-accuracy-for-large-shape-and-ac.patch) | [012](../findings/012-statrs-gamma-cdf.md) (`gamma_lr`, `gamma_ur` and the `Gamma`, `ChiSquared`, `Erlang`, `InverseGamma`, `Chi` and `Poisson` cdf and sf for large shape and subnormal results), [032](../findings/032-statrs-gamma-lr-zero.md) (x = 0 and x = +inf), and through it [024](../findings/024-statrs-inverse-gamma-cdf.md) (`InverseGamma` tiny x) and most of [035](../findings/035-statrs-chi-cdf.md) (`Chi` panics) | statrs 0.19.1 with patch 0001 | Milestone 7, part 74: the second of the series; clears 331 reference points (012 156, 032 12, 024 60, 035 103). Held: nothing is submitted until the project is finished and tested |
| [statrs/0003-Fix-incomplete-beta-prefactor-the-1e-15-cut-off-and-.patch](statrs/0003-Fix-incomplete-beta-prefactor-the-1e-15-cut-off-and-.patch) | [019](../findings/019-statrs-beta-cdf.md) (`beta_reg`: the prefactor, the exact 1 within 1e-15 of x = 1, the 140-step cap; `Beta`, `Binomial` and `NegativeBinomial` cdf and sf through it), and through it part of [010](../findings/010-statrs-students-t.md) (`StudentsT`), [021](../findings/021-statrs-fisher-snedecor-cdf.md) (`FisherSnedecor`) and [067](../findings/067-statrs-binomial.md) | statrs 0.19.1 with patches 0001 and 0002 | Milestone 7, part 75: the third of the series; clears 1,475 reference points (019 1,227, 021 191, 010 56, 067 1). The callers' rounded arguments and shapes of 1e6 and more are part 76's. Held: nothing is submitted until the project is finished and tested |
| [statrs/0004-Fix-the-beta_reg-callers-rounded-arguments-and-add-B.patch](statrs/0004-Fix-the-beta_reg-callers-rounded-arguments-and-add-B.patch) | [019](../findings/019-statrs-beta-cdf.md) (`Beta::sf`'s `1 - cdf`, both shapes large: Temme's expansion BASYM), [010](../findings/010-statrs-students-t.md) (`StudentsT`'s rounded h and overflowing x^2), [021](../findings/021-statrs-fisher-snedecor-cdf.md) (`FisherSnedecor`'s rounded argument and `1 - cdf`), [067](../findings/067-statrs-binomial.md) and [070](../findings/070-statrs-negative-binomial.md) (the rounded 1 - p; `NegativeBinomial`'s k + 1 above 2^53) | statrs 0.19.1 with patches 0001 to 0003 | Milestone 7, part 76: the fourth of the series; clears 900 reference points (021 446, 010 236, 070 141, 019 72, 067 5). `pmf` and `ln_pmf` of 067 and 070 are part 79's. Held: nothing is submitted until the project is finished and tested |
| [statrs/0005-Solve-gamma-and-discrete-quantiles-to-full-accuracy.patch](statrs/0005-Solve-gamma-and-discrete-quantiles-to-full-accuracy.patch) | [013](../findings/013-statrs-gamma-inverse-cdf.md) (`Gamma`, `ChiSquared` and `Erlang` `inverse_cdf`: a new solver on the logarithm of the smaller tail) and [066](../findings/066-statrs-poisson-inverse-cdf.md) (the default `DiscreteCDF::inverse_cdf`: sf above the median, no overflow, no panic) | statrs 0.19.1 with patches 0001 to 0004 | Milestone 7, part 77: the fifth of the series; clears 581 reference points (013 451, 066 92, 052 38). 19 points at q = 5e-324 stay 066 (no search on a rounded cdf can find them), and 29 now fail through the Hypergeometric and DiscreteUniform findings 052 and 072 (11 were 066's; 18 Hypergeometric points at N = 1e18 passed before because the old search never used statrs's wrong sf). Held: nothing is submitted until the project is finished and tested |
| [statrs/0006-Solve-the-beta-t-and-F-quantiles-to-full-accuracy.patch](statrs/0006-Solve-the-beta-t-and-F-quantiles-to-full-accuracy.patch) | [020](../findings/020-statrs-beta-inverse-cdf.md) (`inv_beta_reg`: an endless loop, a panic below p = 1.5e-162 and an absolute stopping test; a new solver on the logarithm of the smaller tail), [011](../findings/011-statrs-students-t-inverse-cdf.md) (`StudentsT::inverse_cdf`: 1 - z lost near the median, overflow in the tails, a loop at infinite freedom) and [022](../findings/022-statrs-fisher-snedecor-inverse-cdf.md) (`FisherSnedecor::inverse_cdf`: `1 / z - 1` near z = 1) | statrs 0.19.1 with patches 0001 to 0005 | Milestone 7, part 78: the sixth of the series; clears 1,422 reference points (022 724, 020 479, 011 219) and 371 property round trips (`Beta` 135, `FisherSnedecor` 149, `StudentsT` 87). Held: nothing is submitted until the project is finished and tested |

## Notes for submission (puruspe)

- Upstream CI runs `cargo fmt --check` and `cargo clippy -- -D warnings`. Both
  already fail on upstream `main` with Rust 1.97 (`src/beta.rs` formatting and
  `clippy::unnecessary_min_or_max` in `src/bessel.rs`), independently of this
  patch; the patch's own lines are formatted.
- Patch 0003 corrects one `Binomial` sf expected value (n = 10, p = 0.3,
  k = 0: 0.9717524751000001, 1 ulp off, with a tolerance below an ulp) to
  0.9717524751, the true value at the double nearest 0.3 rounded; the commit
  message says why. It makes four private helpers of `function::gamma`
  `pub(crate)` for the prefactor.
- The commit author is a placeholder (`Claude <noreply@anthropic.com>`); the
  owner would normally submit under their own name (`git am` then
  `git commit --amend --reset-author`).

## Notes for submission (statrs)

- The patch is against the statrs 0.19.1 crates.io source, not a git clone:
  check that it applies to the upstream tag before offering it.
- Patch 0001 also corrects four expected values in statrs's own tests that
  matched the old errors (three `LogNormal` sf values, one Mann-Whitney exact
  p-value); the commit message says why.
- Patch 0002 corrects one `Poisson` sf expected value (1.2e-15 off), turns
  four tests that expected an error at x = +inf into tests of the limits, and
  raises five `gamma_li` and `gamma_ui` tolerances at a = 2.5 and 5.5 that
  were below the error of statrs's own `gamma` there (2.8e-15 and 4.1e-15
  relative); the commit message says why.
- Patch 0004 adds six tests and changes none.
- Patch 0005 adds six tests and replaces `test_integer_bisection` with
  `test_integral_search`, because the crate-private function it tested is
  replaced; it removes `prec::convergence`, which only the old gamma solver
  used.
- Patch 0006 adds four tests and changes none.
- The commit author is a placeholder (`Claude <noreply@anthropic.com>`), as
  for puruspe.

## Draft pull request text (puruspe)

For the owner to post if approved; the commit message in the patch carries
the technical detail (each method, its source, and the checks).

> **Fix wrong answers and accuracy loss in `betai`, `ln_gamma`, `gammp`, `gammq`, `invgammp` and `invbetai`**
>
> Checking puruspe 0.4.4 against mpmath (arbitrary precision) turned up
> wrong answers in six functions, plus a general accuracy loss of about
> 1e-10. Examples, with the true values:
>
> - `betai(1e4, 1e4, 0.5)` is 0 (true 0.5); `betai(1e3, 500.0, 0.6)` is
>   1.05 (true 4.8e-8); `betai(1.0, 0.5, 0.9999999999)` is 0.197 (true
>   0.99999).
> - `ln_gamma(-5.25)` is NaN, `ln_gamma(1e-20)` is +inf, `ln_gamma(1.0)`
>   is -5.2e-12 (true 0).
> - `gammp(100.0, 50.0)` is NaN, as for every a >= 100 with
>   0.2a <= x < a; `gammq(1.0, 50.0)` is 0 (true 1.9e-22); `gammq(0.01, 1e-20)` is 1 (true
>   0.365).
> - `invgammp(0.1, 1000.0)` and `invbetai(0.5, 1e4, 1e4)` panic;
>   `invgammp(1e-50, 2.0)` is 1.9e-9 (true 1.4e-25).
>
> The patch keeps the public API and the Numerical Recipes structure where
> it works, and replaces the parts that fail with methods from published
> papers and the DLMF (DiDonato and Morris 1986 and 1992, Temme 1979 and
> 1996; cited in the code). No code is copied from any library.
>
> On 5,289 reference points for these functions (mpmath, 40 to 100
> digits), 0.4.4 is wrong or more than 1e-12 off at 3,321 (2e-13 for
> `ln_gamma` and the inverses); after the patch at none, and the worst
> relative error is 3.0e-13. The same holds for 20,000 random `betai`
> inputs with a and b from 0.01 to 1e5 (worst 3.0e-13) and 1,894 random
> `invbetai` quantiles (worst 2.7e-14). Regression inputs for each fix are
> added to `tests/beta_test.rs` and `tests/gamma_test.rs`; all existing
> tests pass.
>
> Not changed: `cargo fmt --check` and `cargo clippy -- -D warnings`
> already fail on `main` with current Rust (`src/beta.rs` formatting and
> one lint in `src/bessel.rs`); the patch's own lines are formatted and
> lint-free.
>
> AI disclosure: the analysis and the patch were written by Claude (an AI
> model by Anthropic) for the rust-sci-verify project, which checks Rust
> numerical crates against mpmath; submitted by me on the project's behalf.
