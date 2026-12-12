# Proposal: a statrs patch for the rows already proven wrong

Status: **approved** (owner, 2026-12-12: "Yes, patch first"). The full
patch is step 1 of the next milestone; its parts are planned with the owner
after the follow-up run (parts 69 to 72), and no patch code is written
before then. Written as a proposal in the Milestone 6 follow-up, part 68
(2026-12-12). Nothing in this file changes code, data or checks, and
nothing goes to statrs or any other project (rule 8 in `CLAUDE.md`; "no
upstream submissions until the project is finished", `docs/status.md`,
decisions).

## The question

Part 64's gap map (`docs/gap-map.md`, "Part 64") found 26 rows, all statrs,
that are already checked here against a dataset and fail with an approved
finding (`next` = `fix (verified)` in `docs/gap-map/scores.csv`). Together
they score 261.0 of the map's 797.6, a third of all the score. Checking them
again adds nothing; the next step for them is a fix.

Should this repository write one combined statrs patch and a `statrs-fix`
crate, the way Milestone 5 did for puruspe (parts 56 to 60: one patch,
applied here, verified against every dataset, nothing sent upstream)?

**Recommendation: yes, as the first step of the next milestone, in about 7
parts** (reasons under "Recommendation" below). **Decided:** the owner chose
this option (1, "Yes, patch first") on 2026-12-12.

## The 26 rows by cause

Each finding below is approved and has its root cause confirmed by
experiment or read from the source (the findings' "Root cause" sections).
The 26 rows fall into seven groups by the code that has to change, plus one
finding (069) that a patch cannot fix without changing statrs's API.

| Group | Rows (score) | Findings | Code that changes |
|---|---|---|---|
| 1. `erfc` constants | `norm.cdf` 15.0, `norm.sf` 9.0, `ndtr` 4.0 (28.0) | 004, 009 | `function/erf.rs` |
| 2. Incomplete beta and its callers | `t.sf` 21.0, `t.cdf` 18.0, `binom.cdf` 15.0, `f.sf` 15.0, `f.cdf` 9.0, `beta.cdf` 6.0, `binom.sf` 6.0, `beta.sf` 3.0 (93.0) | 019, 010, 021, 067 (cdf part) | `function/beta.rs` `beta_reg`; `cdf`/`sf` of `StudentsT`, `FisherSnedecor`, `Beta`, `Binomial`, `NegativeBinomial` |
| 3. Incomplete gamma | `chi2.sf` 10.0, `gammainc` 6.0, `chi2.cdf` 3.0, `gamma.sf` 1.0 (20.0) | 012, 032 | `function/gamma.rs` `gamma_lr`, `gamma_ur` and their `checked_` forms |
| 4. Quantile solvers | `t.ppf` 33.0, `chi2.ppf` 18.0, `gamma.ppf` 6.0, `f.ppf` 6.0, `beta.ppf` 3.0, `binom.ppf` 3.0 (69.0) | 011, 013, 020, 022, 066 | `inv_beta_reg`; `inverse_cdf` of `Gamma`, `StudentsT`, `FisherSnedecor`; the default `DiscreteCDF::inverse_cdf` |
| 5. Hypothesis-test p-values | `ttest_1samp` 9.0, `chisquare` 9.0, `mannwhitneyu` 9.0 (27.0) | 026, 027, 050 | `stats_tests/ttest_onesample.rs`, `chisquare.rs`, `mannwhitneyu.rs` |
| 6. `digamma` | `digamma` 18.0 | 031 | `function/gamma.rs` `digamma` |
| 7. Binomial pmf | `binom.pmf` 6.0 | 067 (pmf part) | `Binomial::ln_pmf` and `pmf` |
| Not patchable as is | none of the 26 (see the correction below) | 069 | would need an API change |

Correction found while grouping: the gap map cites findings 067 and 069 for
`binom.ppf` (`scores.csv` row 90, `rust-match.csv`), but its 38 failing
points are listed under finding **066** (the default discrete quantile
search; `crates/check-statrs/src/verify.rs`, check
`Binomial::inverse_cdf`, list `BINOM_PPF`). Finding 069 is about
distributions with an unbounded support at level 1 (Poisson, Geometric,
NegativeBinomial), and a binomial quantile at level 1 is n, which is
finite. The row's score does not change (066 is high severity too, gap 3).
This PR corrects the citation in `scores.csv`, `rust-match.csv` and
`docs/gap-map.md`.

### What each group's fix would be

Sources: every method below is from a published paper or the DLMF, or is
code this repository already wrote from those papers in Milestone 5
(`fixes/puruspe/`, `crates/puruspe-fix`, written "from the papers, no code
copied"). That code is this project's own work, and both puruspe
(MIT OR Apache-2.0) and statrs (MIT) allow it, so it can be reused. Not
reused: the parts of the puruspe fix that keep Numerical Recipes'
structure (`betacf`, `gser`, `gcf`, the 18-node quadrature `betaiapprox`,
`erfccheb`), because Numerical Recipes is not a clearly licensed source
(rule 7). No Cephes.

1. **`erfc` constants** (findings 004 and 009). statrs's `erf_impl` follows
   Boost.Math's `erf_imp` but writes its 13 interval constants as decimal
   doubles where Boost declares them as floats, so each is off by 5e-12 to
   4.3e-11. Fix: use the float-rounded values (`<constant>_f32 as f64`).
   Source: Boost.Math's declarations (Boost Software License 1.0), which
   statrs's code already follows. Already confirmed by experiment: a copy
   with this change passes all 281 `erfc` points (worst 3.8e-16), and
   finding 039 shows it also removes every `LogNormal` failure.
2. **Incomplete beta and its callers** (findings 019, 010, 021, 067's
   cdf part). `beta_reg` is the Numerical Recipes continued fraction with
   four confirmed problems: a cut-off that returns exactly 1 when x is
   within 1e-15 of 1, a prefactor built from separately rounded
   `ln_gamma` values (up to 2e-11 lost from rounding alone), a cap of 140
   iterations (wrong answers, even negative "probabilities", for shapes
   above about 5e5: at n = 1e8, p = 0.5, `Binomial`'s `cdf(5e7)` is -0.541), and callers
   that form 1 - x from a rounded x (StudentsT with huge or tiny |x|, F
   for large d1 x / d2, Binomial's `1.0 - p`). Fix:
   - the prefactor x^a (1 - x)^b / B(a, b) in DiDonato and Morris's
     form (BRCOMP, ACM TOMS 18, 1992; Temme, Special Functions, 1996,
     11.3), reused from Milestone 5 part 57 (`beta_power_terms`,
     `rgamma_scaled`, `rlog1_scaled`);
   - no 1e-15 cut-off; an iteration limit large enough to converge, with
     a convergence test instead of a fixed cap;
   - for one parameter small and the other large, DiDonato and Morris's
     BGRAT and BUP (reused from part 60), which also cover StudentsT for
     large df (a = df/2, b = 1/2);
   - for both parameters large (Binomial and NegativeBinomial with n up
     to 1e8, F with both d around 1e5): first the uncapped continued
     fraction with the careful prefactor; if that misses the bound, the
     uniform asymptotic expansion (DiDonato and Morris's BASYM, 1992;
     DLMF 8.18). This piece is new: the puruspe fix used Numerical
     Recipes' quadrature there, which is not reused;
   - a private entry that takes x and y = 1 - x separately, so that
     `StudentsT` passes x^2 / (df + x^2) and df / (df + x^2) (with logs for
     |x| > 1.34e154), `FisherSnedecor` passes d2 / (d1 x + d2), and
     `Binomial` and `NegativeBinomial` take the complement from p (as Boost
     and SciPy do) instead of rounding 1 - p first. The public
     `beta_reg(a, b, x)` keeps its signature and errors.
3. **Incomplete gamma** (findings 012 and 032). `gamma_lr` and `gamma_ur`
   lose up to 1.2e-9 for large shapes (the terms of `a ln x - x -
   ln_gamma(a)` cancel), flush subnormal results to 0, and panic at x = 0.
   Fix, reused from Milestone 5 part 58: the prefactor
   R(a) exp(-a g((x - a)/a)) (DiDonato and Morris, ACM TOMS 12, 1986),
   Temme's uniform expansion for a >= 20 near the mean (SIAM J. Math.
   Anal. 10, 1979; DLMF 8.12), the smaller of P and Q computed directly,
   scaling in log space so subnormal results survive, and P(a, 0) = 0,
   Q(a, 0) = 1 (and the reverse at +inf) instead of an error. The series
   and continued fraction themselves are written from DLMF 8.7.1 and
   8.9.2.
4. **Quantile solvers** (findings 011, 013, 020, 022, 066). statrs's
   `inv_beta_reg` (AS 64 / AS 109) loops forever when its Newton step
   overflows, panics for p below 1.5e-162 (x * x underflows in the start
   value) and stops on an absolute test; `Gamma::inverse_cdf` stops on an
   absolute 1e-9 test and after 100 steps; F's last step 1/z - 1 loses
   everything near z = 1; the discrete default search compares a rounded
   cdf with p near 1. Fix: Milestone 5 part 59's solver (Newton on the
   logarithm of the smaller tail, in ln x or ln(x/(1 - x)), with a
   bracket, bisection, an iteration limit and an ulp-sized stopping test;
   DiDonato and Morris 1986 and 1992), on top of groups 2 and 3.
   `StudentsT` solves on the smaller tail of the beta ratio; `F` solves
   for 1 - z directly; the discrete search compares sf with 1 - p above
   the median (statrs's continuous default already does this). Hill's
   start for t quantiles (ACM Algorithm 396, 1970) is an option if the
   step count matters.
5. **Hypothesis-test p-values** (findings 026, 027, 050). Each test forms
   a small p-value as `1.0 - cdf(..)`, which returns 0 below 1.1e-16 and
   loses digits below about 1e-5. Fix: call statrs's own `sf`. The exact
   Mann-Whitney p-value also takes the wrong tail whenever the first
   sample is the shorter one (it returns 1 minus the right answer): drop
   that `1.0 -`. Off the grid, a compensated (Neumaier) sum for the
   t-test's mean. No algorithm to port; these are corrections to statrs's
   own code. `f_oneway` (finding 028, not one of the 26 rows) has the same
   p-value pattern and could take the same change plus two-pass sums of
   squares.
6. **`digamma`** (finding 031). Near the positive zero x0 = 1.4616...
   terms of size 2.5 cancel to 0 (wrong sign at the double nearest x0),
   and for negative x the reflection rounds pi x (1.5% off at
   -1e15 + 0.5). Fix: a Taylor series in x - x0 with x0 held as two
   doubles and coefficients psi^(k)(x0)/k! computed with mpmath (DLMF
   5.15, as part 56 did for `ln_gamma`), and the reflection DLMF 5.5.4
   with the argument reduced exactly (already confirmed for the negative
   points).
7. **Binomial pmf** (finding 067's pmf part). `ln_pmf` sums three terms of
   size n ln n that cancel (3.1e-7 off at n = 1e8) and rounds 1 - p
   (`ln_pmf(0)` is 0 for every p < 1.1e-16). Fix: Loader's saddle-point
   form (C. Loader, "Fast and Accurate Computation of Binomial
   Probabilities", 2000: Stirling remainders and the deviance formed
   without cancellation) and `ln_1p(-p)`. R implements Loader's method,
   but R is GPL, so the code is written from the paper. The same two
   helpers would also fix `Poisson::pmf` (finding 065) and, with group 2's
   prefactor, `NegativeBinomial::pmf` (finding 070); both are outside the
   26 rows.
8. **Level 1 of an unbounded discrete quantile** (finding 069). statrs
   returns `u64::MAX` (or 0 for Poisson rates below 5.6e-17) where the
   true quantile is +inf. A `u64` cannot hold +inf, so any patch that
   keeps statrs's API still returns a finite count there, which this
   project judges "crate wrong" (`docs/conventions.md`). Fixing it means an
   API change (an `Option` or error at level 1), which is statrs's
   maintainers' choice, not a patch's. Recommendation: leave it out; its
   834 listed points (77 grid, 757 property) stay expected failures.

### What each group clears, effort and risks

"Clears" counts the points listed today under the group's findings in
`crates/check-statrs/src/expected.rs` (grid points, then property-check
points), which the `statrs-fix` crate is meant to pass. The pinned statrs
0.19.1 keeps failing exactly as listed; its lists do not change. The
counts are targets: each part reruns every statrs dataset and the
property checks against the fix crate and reports what actually passes,
as Milestone 5 did. Some points need two groups (the Mann-Whitney
asymptotic p-values need groups 1 and 5), so a list empties only when
every group it depends on is in.

| Group | Clears (grid + property) | Parts | Main risks |
|---|---|---|---|
| 1. `erfc` constants | 004: 111; 009: 678 (with group 5 for 268 Mann-Whitney points). Also 039: 616, confirmed in that finding | small, in part 1 | None known: the fix is confirmed on 281 grid and 40,000 off-grid points |
| 2. Incomplete beta and callers | 019: 1,350 + 421; 010: 288; 021: 634 + 105; 067: 7 (`BINOM_CDF_ROUNDED`) | 2 | The large-a-and-b method is new work (BASYM); shapes up to 5e7 for Binomial have never been run through the careful prefactor; the public `beta_reg` must keep its behaviour for valid inputs and its errors for invalid ones |
| 3. Incomplete gamma | 012: 156 + 13; 032: 12 | 1 | Mostly reuse; accepting x = 0 changes `checked_gamma_lr`'s documented error, which statrs's own tests may assert |
| 4. Quantile solvers | 011: 219 + 87; 013: 340 + 79; 020: 479 + 135; 022: 724 + 149; 066: 120 + 100 | 2 | Depends on groups 2 and 3; must never loop (today 24 grid points never return, judged by the 5 s per-call limit); `ChiSquared` and `Erlang` share `Gamma`'s solver, so one change moves three checks |
| 5. Test p-values | 026: 60; 027: 43; 050: 180 | small, in part 1 | Accuracy of the small p-values then rests on groups 1 to 3, so some points clear only later |
| 6. `digamma` | 031: 9 | small, in part 1 | Low; the coefficients need a test against mpmath |
| 7. Binomial pmf | 067: 410 (`BINOM_PMF`, `BINOM_LOGPMF`) + 10 (`BERNOULLI_LOGPMF`) + 57 | 1 | Loader's method is new code here (not in the puruspe fix) |
| 8. Finding 069 | none (834 stay) | none | Needs an API change |

Totals: about **6,976 of the 17,853 points** listed today under statrs
findings (39%): every list of 17 of the 59 statrs findings that have
lists (004, 009, 010, 011, 012, 013, 019, 020, 021, 022, 026, 027, 031,
032, 050, 066 and 067). On top of that, group 1 also clears finding 039's
616 points, and 028, 065 and part of 070 could be taken along. Every one of the 26 rows would have all its listed points
pass in the fix crate.

Risks that apply to the whole patch:

- **The fix crate's mechanics.** Guardrail 9 (`scripts/check_fixes.py`)
  compares top-level `fn`, `const` and `static` items. Most statrs changes
  are methods inside `impl` blocks (`impl ContinuousCDF for StudentsT`).
  Part 1 has to extend the guardrail to compare `impl` methods (and the
  struct definitions they need) or to compare whole files of a vendored
  copy of statrs (32,000 lines). Either is a change to a guardrail, listed
  under "Checks changed" in that PR. Recommended: `impl` methods, to keep
  the repository small, with whole files as the fallback.
- **statrs's own test suite** must pass on the patched crate
  (`check_fixes.py --run-tests`). Where a statrs test asserts one of the
  wrong values, the patch has to change that test, which an upstream
  reviewer would look at closely; the PR for each part lists any such
  test.
- **Size.** The puruspe patch touched 6 functions; this one touches about
  20 functions and methods in about 13 files. Mutation testing of that much new
  code needs exclusions with reasons, as in parts 57 to 60, and the CI
  mutants job will run longer.
- **Users see no change yet.** The fix lives in this repository. statrs
  users get it only if the owner approves a submission at the end of the
  project, and statrs's maintainers accept it. Until then the gap map's
  261.0 stays a gap for anyone using statrs; what the patch buys now is a
  verified, ready fix and proof of what is achievable.
- **Scope creep.** Many other statrs findings sit next to this code
  (Weibull, Pareto, Cauchy, Triangular, Uniform, Hypergeometric, the KS
  and Anderson-Darling tests, ...). The proposal takes only what shares
  the changed code. Anything else is a separate decision.

## The parts, if yes

The next milestone (7) would start with these parts, one at a time, each
merging its own PR, like parts 56 to 60:

1. `statrs-fix` crate and guardrail 9 extension; groups 1, 5 and 6 (the
   small, already-confirmed fixes).
2. Group 3, the incomplete gamma.
3. Group 2 core: `beta_reg`'s prefactor, cut-off, iteration limit, and
   the small-parameter sums.
4. Group 2 callers and large shapes: StudentsT, F, Binomial and
   NegativeBinomial arguments; the large-a-and-b method.
5. Group 4, gamma side: `Gamma` (`ChiSquared`, `Erlang`) and the discrete
   search.
6. Group 4, beta side: `inv_beta_reg`, `StudentsT`, `FisherSnedecor`.
7. Group 7, the binomial pmf (and, if the owner wants them, Poisson and
   NegativeBinomial pmf), then one combined patch
   `fixes/statrs/0001-...patch`, random off-grid checks, the findings
   marked "fixed in the fix crate", and draft pull request text in
   `fixes/README.md`. Not submitted.

Roughly 7 parts (Milestone 5 took 5 for puruspe's 6 functions; this patch
has more callers and one method that has to be written new). Each part
keeps the rules: mpmath decides, no check loosened, every expected failure
cites its finding, nothing contacts another project.

## Step 1 of the next milestone, with and without the patch

- **With the patch (yes):** step 1 is the 7 parts above, like Milestone 5:
  patch, verify against every statrs dataset and property check, one
  combined patch held in `fixes/statrs/`. After it, the dataset work below.
- **Without it (no):** step 1 is building datasets for draft findings 082
  to 138, most-scored first (`docs/gap-map.md`, "The order", step 1):
  `pearsonr` (088), `linregress` (101), `skew` (102), `chi2_contingency`
  (120), `f.isf` (086), `gamma.pdf` (082), `studentized_range.sf` (122),
  `spearmanr` (088), then the rest in `scores.csv` order. Each dataset gives
  its draft finding the tested mpmath route of checklist step 2, so it can
  be approved. The 26 rows stay "fix (verified)" with their expected
  failures; the patch can still be chosen later.

## Recommendation

Yes, and do it first. Three reasons:

1. **Size.** The 26 rows are a third of the whole gap score (261.0 of
   797.6) and include six of the top ten rows (`t.ppf` 33.0, `t.sf` 21.0,
   `digamma`, `chi2.ppf` and `t.cdf` at 18.0, `norm.cdf` 15.0). No other step 1 work moves
   that much.
2. **Reuse while it is fresh.** Groups 3 and 4 and most of group 2 are
   the methods Milestone 5 already wrote and verified (worst 3.0e-13 on
   every puruspe dataset); the harness needs nothing new except the fix
   crate's mechanics. Only the large-a-and-b beta method and Loader's pmf
   are new.
3. **No new rules.** Unlike steps 3 to 5 of the roadmap, nothing here
   needs a new judging rule or conventions change from the owner.

The main argument for no: the patch changes nothing for statrs users
until a submission is approved at the end of the project, while the draft
datasets turn 57 draft findings into approved ones, which is verification
progress now. A middle path is to approve only part 1 (groups 1, 5 and 6:
small, mostly already confirmed, about 1,100 points plus LogNormal's
616) and decide the rest after it.
