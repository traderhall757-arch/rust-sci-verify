# Proposal: where Fresnel goes in the order

Status: **approved, option B** (owner, 2026-12-12: "b"). Written in the
Milestone 6 follow-up, part 70 (2026-12-12). Nothing in this file changes
code, data, conventions, tolerances or checks; the follow-up PR recorded
option B in `docs/roadmap.md` (step 2) and `docs/status.md`. No finding is written here (next finding number stays 139).
Nothing goes to any other project (rule 8 in `CLAUDE.md`): the puruspe
issue below was only read as a public page.

## The question

Part 64 put the missing special functions (Fresnel, exponential, sine and
cosine integrals, Struve, zeta) last, as step 6 of "Order after Milestone
6" in `docs/roadmap.md`, because none of the 85 surveyed packages uses
Fresnel (`docs/gap-map.md`, part 61: `fresnel` 0 packages), so its score
(use x gap / effort) is 0. The one reason from outside the corpus to move
it up is puruspe issue #20, a request since 2024 to add the Fresnel
integrals S(x) and C(x) to puruspe.

Should Fresnel stay last, be checked early, or be built early?

**Recommendation: option B, check the Rust Fresnel functions that already
exist early (one part, in step 2), and build our own only at step 6**
(reasons under "Recommendation"). **Decided:** the owner chose option B
on 2026-12-12.

## What changed since part 64: Rust already has Fresnel

Part 64 called Fresnel "missing" because the crates matched in part 62
(puruspe, statrs, special) lack it. A search of crates.io (2026-12-12,
query "fresnel", plus the special-function crates part 62 found) shows
five crates that have it:

| Crate (version) | Downloads (all / recent) | Source of the code | License |
|---|---|---|---|
| xsf 0.7.0 | 781,480 / 395,413 | SciPy's xsf `fresnel.h` (Cephes `fresnl`) | BSD-3-Clause |
| spec_math 0.1.6 | 65,453 / 24,090 | Cephes `fresnl` | MIT OR Apache-2.0 |
| scirs2-special 0.6.6 | 22,540 / 3,637 | its own | Apache-2.0 |
| fresnel 0.1.0 | 5,778 / 839 | Cephes `fresnl` | Apache-2.0 OR MIT |
| few_special_functions 0.2.2 | 717 / 637 | Zaghloul and Alrawas (2024), via FewSpecialFunctions.jl | MIT |

Downloads count the whole crate, not Fresnel. xsf is already the matched
crate for 11 gap-map rows (8 in step 2: `binom`, `iv`, `polygamma`,
`inv_boxcox`, `jv`, `k0`, `loggamma`, `wofz`; 3 in step 1), so step 2
adds a `check-xsf` crate in any case.

So for a Rust user the question is not "is there a Fresnel?" but "which
one is right?". Only puruspe, the crate issue #20 is about, lacks one.

## Spot check of the existing crates (scratch, not committed)

Method (as part 63's spot checks; scripts in a scratch directory, not
committed, rule 6): the crates were built in a fresh `cargo new` project
and run on 4,200 random points (Python `random.Random(70)`: 1,500 with
log10 x uniform in [-320, 300], 2,500 with log10 x in [-3, 8], and the
negatives of 200 of them), then on a dense scan of 15,151 points
(x = 10^(k/50), k = -150 to 15,000). Reference: `mpmath.fresnels` and
`mpmath.fresnelc` at 50 and at 100 significant digits plus 2 log10 x
extra (the phase pi x^2 / 2 needs them; at 50 digits flat the two
precisions disagree from x near 1e25), which agreed everywhere; 300
points in [1e-3, 1e6] also checked against an independent route,
C + iS = (1 + i)/2 erf(sqrt(pi)/2 (1 - i) x) (DLMF 7.5.7). A
value passes when its relative error is at most max(1e-13, 2 kappa
2^-53), kappa = |x f'(x) / f(x)| (|x sin(pi x^2/2) / S| for S), part
63's rule for scalars. SciPy 1.18.1 passes every random point.

| Crate | Random points failing (S, C) | What is wrong |
|---|---|---|
| xsf 0.7.0 | 0, 0 | Nothing on the random points. In the dense scan, one point: S(6.6e8) has error 1.9e-9 against an allowance of 7.5e-10; a dataset would settle it. |
| spec_math 0.1.6 | 404, 407 | NaN instead of +-0.5 for \|x\| above about 1.34e154 (x * x overflows, then cos(inf)); also errors up to 8.5e-10 at a few points between 1e7 and 1e13 where kappa is near 0. |
| fresnel 0.1.0 | 405, 406 | The same as spec_math (the same Cephes code); errors up to 1.0e-8. |
| scirs2-special 0.6.6 | 1,038, 1,627 | Silently wrong at ordinary arguments, from x near 2.75 up to 1e12: S(4) = 0.42051568 (true 0.42051575, 1.7e-7 off), C(10) = 0.5 (true 0.49989869), and S(5.95) = -4.5e14 (true 0.468). |

few_special_functions was not built (717 downloads; it ships its own
mpmath tests).

If confirmed by a dataset, scirs2-special would be a high-severity
finding (silent wrong answers) and spec_math and fresnel a medium one (NaN
instead of an answer). They would be drafted, with the checklist of
`findings/README.md`, in the part that adds the datasets, not here.

## The options

### A: keep Fresnel last (no change)

Fresnel is checked and, if wanted, built in step 6, after the statrs
patch (about 7 parts), the statistics datasets and steps 2 to 5.

- **Cost now:** nothing.
- **Value:** the order follows the scores, which come from use, and
  nothing that is used waits for an unused function.
- **What is lost:** the scirs2-special and Cephes-copy errors above stay
  unrecorded until step 6, and the one outside request waits longest.

### B: check the existing Fresnel functions early, build later (recommended)

One part, placed in step 2 (special functions in use), after the statrs
patch the owner chose as step 1; its natural place is right after the
part that adds `check-xsf`.

- **What it adds:** datasets `fresnel_s` and `fresnel_c` (the mpmath
  route above, with the extra digits, tested in
  `reference/tests/test_functions.py` against the erf route and the power
  series, DLMF 7.6.4 and 7.6.6; tolerance from the condition number, as
  for `yv` and `jv`; points from 1e-320 to 1e300, x = 0, +-inf, and
  `overflow`-style tags wherever a rule needs them); checks of
  `xsf::fresnel` in `check-xsf` and, if the owner wants them, of
  scirs2-special and spec_math in their own check crates (rule: one check
  crate per verified crate); findings with the full checklist for what
  fails.
- **Cost:** one part. Scalar function, so the harness is unchanged
  (gap-map effort 1). The only new piece is the reference route's extra
  precision for large x.
- **Value:** tells Rust users that the most-downloaded Fresnel (xsf) is
  right, if the dataset agrees with the spot check, and records the wrong
  ones; makes the dataset that any later build needs anyway, so no work
  is wasted if the owner later moves the build up.
- **What it does not do:** puruspe still has no Fresnel, so issue #20 is
  not answered until step 6.

### C: build Fresnel for puruspe early

About three parts, right after step 1 (the statrs patch) or before it:
(1) the datasets and checks of option B; (2) a real-argument S(x), C(x)
for puruspe as a second puruspe patch and an extension of `puruspe-fix`;
(3) hardening (argument reduction of pi x^2 / 2 for large x, the
tails, mutation testing).

- **Source to port:** clearly licensed candidates are Zaghloul and
  Alrawas, *Numerical Algorithms* 96, 489-506 (2024), with MIT-licensed
  reference code, and the DLMF series and auxiliary-function expansions
  (7.6.4, 7.6.6, 7.12). Not Cephes (rule 7). The choice and its tests
  belong to the build part. puruspe's own `faddeeva` cannot be reused for
  the erf route as it stands: findings 061 and 062 found it wrong in
  places, and the issue thread notes that a complex route would need a
  complex type puruspe does not use.
- **Cost:** about three parts, which delay whatever they are placed
  before; placed before step 1 they delay the statrs patch the owner
  chose first.
- **Value:** puruspe gets a verified Fresnel, the one place in Rust that
  lacks one, and issue #20 has an answer ready.
- **What it does not do:** it does not reach puruspe any sooner.
  Nothing is submitted upstream until the whole project is finished and
  tested, and every submission needs the owner's approval per item
  (decisions of 2026-10-14; rule 8). Until then the work sits in this
  repository like the puruspe patch of Milestone 5, which already waits.

## Recommendation

**B.** The value of building early (option C) is an answer to issue #20,
but no answer can be sent before the end of the project, so building
early buys nothing upstream that building at step 6 would not, and it
costs about three parts in front of work that is used. Checking early
(option B) costs one part, fits step 2 because `check-xsf` is added there
anyway, and already has something to report: one wrong crate with
silently wrong answers at ordinary arguments and two copies that return
NaN. Its dataset is the first part of option C, so it keeps C open.

Option A is the right choice if the owner wants the order to follow the
scores strictly: Fresnel has no use in the corpus, so the score alone
never moves it.

## What each choice leads to

- **A:** no change; the follow-up PR records "Fresnel stays in step 6".
- **B:** the follow-up PR adds one part, "Fresnel datasets and checks of
  the existing crates", to step 2 of `docs/roadmap.md`, after the
  `check-xsf` part; building stays in step 6.
- **C:** the follow-up PR moves "build Fresnel for puruspe" (about three
  parts) to the place the owner names, most likely right after the statrs
  patch; the other missing special functions stay in step 6.
