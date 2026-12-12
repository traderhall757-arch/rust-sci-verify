# Part 72: part 63's three judgment calls

Part 63 (batch 63d, 2026-12-11) spot-checked three rows where the verdict
depended on a judgment call rather than a plain comparison with the
allowance: `logit` counted as **pass**, `boxcox` counted as **pass**, and
`detrend` counted as **wrong** (draft finding 127). This file lays out the
evidence for each so the owner can keep or overrule each call. Part 72
reran the key cases against the crates at the pinned versions (method at
the end).

**Decision (owner, 2026-12-12): "Overrule all three".** Applied in the
follow-up PR of part 72: `logit` wrong (draft finding 142), `boxcox`
inaccurate (draft finding 143; the lambda estimate keeps its pass),
`detrend` inaccurate (draft finding 127 rewritten); the gap total is
775.1 (`docs/gap-map.md`, section "Part 72").

## Summary

| Call | Part 63 verdict | What the evidence shows | Suggestion |
|---|---|---|---|
| `logit` (statrs 0.19.1) | pass | Up to 50% relative error near p = 1/2 where SciPy is exact; passes only because the condition-number allowance is about 2 there | **Overrule**: wrong, low severity, new draft finding 142 |
| `boxcox` (u-numflow 0.17.0) | pass | The transform switches to ln y for \|lambda\| < 1e-10 (documented): up to 3.55e-8 relative error where SciPy is exact. The lambda estimate stays inside its documented 1e-6 step | **Overrule in part**: inaccurate (the transform), low severity, new draft finding 143; the lambda estimate keeps its pass |
| `detrend` "constant" (scirs2-signal 0.6.6) | wrong (draft 127) | Under array rule C (owner, 2026-12-12) the cases part 63 tested pass; long arrays on a large offset still fail C, by up to 330 times the allowance | **Overrule**: inaccurate, draft finding 127 kept and rescoped to what C fails |

If all three suggestions are taken, the gap total goes from 770.6 to
775.1 (`logit` +3.0, `boxcox` +1.5, `detrend` unchanged at 1.5).

## 1. `logit` (statrs `logistic::logit`)

**What it does.** statrs computes `ln(p / (1 - p))`
(`src/function/logistic.rs`, line 24). The ratio is rounded before the
log is taken. Near p = 1/2 the ratio is close to 1, so one rounding of the
ratio is a large share of the tiny answer.

**What was tested.** Part 63: 23 points against mpmath
`log(p / (1 - p))` at 50 and 100 digits. Part 72 added a scan of 3,581
points with p = 1/2 + d, d log-uniform from 2^-54 to 0.4999, both signs
(NumPy `default_rng(72)`), and ran every point through statrs itself.

**Worst error against mpmath.** 0.5 relative at p = 0.49999999999999994
(true value -2.22e-16, statrs -1.11e-16). Over the scan:

| Distance of p from 1/2 | statrs worst relative error |
|---|---|
| 1e-16 to 1e-12 | 0.17 (0.5 at the closest point) |
| 1e-12 to 1e-8 | 2.7e-5 |
| 1e-8 to 1e-4 | 3.4e-9 |
| 1e-4 to 1e-3 | 3.4e-13 |
| 1e-3 to 0.5 | 3.2e-14 |

statrs is beyond 1e-13 whenever p is within about 2.6e-4 of 1/2 (2,442 of
the 3,581 points) and beyond 1e-6 within about 2.6e-11 (265 points). Its
absolute error is never above 2.9e-16.

**Allowance used and why.** Part 63's method gives scalar functions
max(1e-13, 2 kappa 2^-53), with kappa the condition number
|p logit'(p) / logit(p)|. Near 1/2, kappa is about 1 / (2 |p - 1/2|),
9e15 at the worst point, so the allowance there is about 2 and the
0.5 error passes. No scan point is beyond this allowance. In words, the
allowance accepts any answer that is exact for an input within about one
rounding of p.

**What SciPy does.** Worst 2.1e-16 relative on the same 3,581 points, none
beyond 1e-13. So the error is not forced by double precision: an exact
formula costs one line (for example `log1p(2p - 1) - log1p(1 - 2p)`, where
2p - 1 is exact).

**The question.** `docs/conventions.md` says tolerances come from
"conditioning and unavoidable rounding". The kappa allowance stands in for
the rounding that no double-precision method can avoid. Here SciPy shows
the rounding is avoidable, so the allowance excuses a real accuracy loss.
It is the only part 63 or part 71 row that passes under the kappa
allowance while its worst error is above 1e-13 and SciPy is exact
(`sph_harm_y` passes at 6.0e-13 too, but SciPy has the same 6.0e-13).

- **Keep (pass):** the allowance was fixed before the crate's results were
  read, and statrs is exact for a neighbouring input; absolute errors stay
  at the rounding level, which is what most uses (the link function of a
  logistic regression) care about.
- **Overrule (wrong, low):** a draft finding 142 for statrs `logit` (low
  severity: the relative error reaches 0.5 but the absolute error is at
  most 2.9e-16, as finding 127 was set low). The row becomes gap 1, score
  3.0. The fix is one line; it could join the statrs patch (step 1 of the
  next milestone) only if the owner widens that patch, which this part
  does not assume.

**Suggestion: overrule.** The conventions call for full accuracy wherever
it is reachable, and SciPy reaches it here.

## 2. `boxcox` (u-numflow `transforms::box_cox` and `estimate_lambda`)

Two things were judged in this row: the transform at a given lambda, and
the lambda that `estimate_lambda` picks.

### The transform

**What it does.** For |lambda| < 1e-10 u-numflow returns ln y instead of
(y^lambda - 1) / lambda (documented in its doc comment; `transforms.rs`,
lines 98 and 124). The two differ by about |lambda ln y| / 2 relative.

**What was tested.** Part 63: 214 cases (transform and estimate). Part 72:
363 transform points through u-numflow itself (y from 1e-300 to 1.7e308,
lambda from 1e-13 to 1.5, 328 with |lambda| < 1e-10; `default_rng(7203)`),
against mpmath `expm1(lambda ln y) / lambda` at 50 digits.

**Worst error against mpmath.** 3.55e-8 relative at y = 1.7e308,
lambda = -9.99e-11 (u-numflow 709.72683689, true 709.72681173), exactly the
|lambda ln y| / 2 the shortcut predicts. 327 of the 328 points with
|lambda| < 1e-10 are beyond 1e-13; every point with |lambda| >= 1e-10 is
within it.

**What SciPy does.** `scipy.special.boxcox` switches to the log only for
|lambda| < 1e-19; its worst on the same points is 1.55e-14, none beyond
1e-13.

### The lambda estimate

**What it does.** A golden-section search for the maximum of the profile
log-likelihood that stops when the bracket is narrower than 1e-6
(documented).

**What was tested.** Part 63: clustered data 1 + 1e-4 U, n = 30, where the
crate's lambda was 1.25e-6 relative off and the exact log-likelihood there
was within 2.4e-14 of its maximum, below one unit in the last place, so
double precision cannot tell the two apart. Part 72 ran the crate on seven
datasets (`default_rng(7204)`, search range -5 to 5) against the exact
maximum found in mpmath at 50 digits:

| Data | Crate lambda error | Log-likelihood below the maximum | SciPy lambda error |
|---|---|---|---|
| clustered 1 + 1e-4 U, n 30 (3 sets) | 0 (maximum at the range end; the crate returns the end exactly) | 0 | 300 to 9,300 (SciPy searches without bounds on a flat likelihood) |
| lognormal, n 30 | 1.5e-7 (6.9e-7 relative) | 500 ulp | 3.1e-9 |
| lognormal, n 200 | 2.0e-7 (1.6e-6 relative) | 51 ulp | 5e-10 |
| exponential, n 100 | 1.6e-7 (9.8e-7 relative) | 780 ulp | 4e-11 |
| chi-square 3 df, n 50 | 8.6e-8 (2.4e-7 relative) | 33 ulp | 3.5e-10 |

So part 63's reason (double precision cannot do better) holds on flat,
clustered data but not on ordinary data: there SciPy finds lambda 50 to
4,000 times more closely, and the crate's lambda is measurably below the
maximum. What does hold everywhere is the crate's documented
tolerance: every error is under the 5e-7 that a 1e-6 bracket allows. A
lambda error of 1e-6 is far below the sampling uncertainty of a Box-Cox
estimate from real data.

### Keep or overrule

- **Keep (pass):** both behaviours are documented, and the row was judged
  against the crate's own documentation.
- **Overrule in part (inaccurate, low):** the transform's documented
  shortcut is judged like any other value: 3.55e-8 is beyond the 1e-13
  allowance and under 1e-6, so "inaccurate", with a draft finding 143
  (low). This matches how part 63 treated documented limits elsewhere:
  xsf `betainccinv` (draft finding 135) is documented to be off at tiny q
  and still counted wrong. The lambda estimate keeps its pass, judged as
  solvers are (against the stopping tolerance), with part 63's reason
  corrected to the one above. The row becomes gap 1, score 1.5.

**Suggestion: overrule in part.** Documentation tells users about the
shortcut, but the repository judges values against mpmath, and finding 135
already set that a documented inaccuracy is still counted.

## 3. `detrend` "constant" (scirs2-signal `detrend::detrend`), draft finding 127

**What it does.** Subtracts the mean, summed left to right
(`src/detrend.rs`, line 92). SciPy uses NumPy's pairwise summation, whose
rounding error grows far more slowly with the length.

**What was tested.** Part 63: 36 fixed cases and a scan (offsets 0, 1e4,
1e8; n = 100, 1000, 4000; 40 arrays each). Allowance max(1e-13, 4 x
SciPy's normwise error on the same array). Worst: 1.25e-6 normwise at
offset 1e8, n = 100, which is 2.3 times that allowance and above 1e-6, so
"wrong".

**What changed: array rule C** (owner, 2026-12-12, "C"). Each element
passes when |v_i - r_i| <= T max(|r_i|, s_i) with T = 1e-13 and, for
`detrend` "constant", the scale s_i = |x_i| + mean |x|
(`docs/array-rule-proposal.md`). The "4 x SciPy" yardstick is dropped.
Part 69 tested finding 127's own 4,000 values near 1e8 under C: 0.020 of
the allowance, a pass.

**Part 72's check under C.** Same kind of data as part 63 (x_i = offset +
1e-3 i + noise of standard deviation 1e-2; `default_rng(72)`), longer
arrays, and one more offset. Worst error divided by the C allowance
(pass at 1 or below):

| Offset | n = 100 to 4,000 | n = 1e5 | n = 1e6 | n = 1e7 | SciPy, worst anywhere |
|---|---|---|---|---|---|
| 0 | 0.028 | 0.11 | 0.090 | not run | 0.0037 |
| 1e4 | 0.033 | 0.059 | 0.32 | 0.81 | 0.0012 |
| 1e8 | 0.027 | 0.081 | 0.18 | 0.35 | 0.0018 |
| 1e12 | 0.053 | **1.7** | **12** | **330** | 0.0018 |

At n = 1e6 with other offsets (`default_rng(7202)`): 0.10 at 1e9, 0.15 at
1e10, **1.6** at 1e11, **5.3** at 3.14e11, **15** at 2.7e12, **30** at
1e13. When the values are nearly equal (their spread is about 1e-8 of the
offset or less), the rounding errors of the running sum stop cancelling
and grow with the length; SciPy's pairwise sum does not.

**What C means for the call.** Every case part 63 tested passes under C,
so the evidence that made the row "wrong" is gone. But the bug in finding
127 is real under C as well: long arrays on a large offset fail, up to 330
times the allowance (an error of about 3.3e-11 of the data's size). Under
part 63's thresholds that is "inaccurate" (beyond the allowance, never
above 1e-6), not "wrong". Linear detrend has no C scale yet (none was
proposed); it is judged when `detrend` gets its dataset.

- **Keep (wrong):** the row stays as recorded and is re-judged with its
  dataset, as part 69 said.
- **Overrule (inaccurate):** the row becomes "inaccurate"; draft finding
  127 stays (low) and is rewritten to the C numbers above (affected inputs:
  long arrays whose spread is about 1e-8 of their offset or less, from
  about n = 1e5). The gap stays 1 (a low-severity finding and an
  inaccurate verdict both score 1), so the score stays 1.5.

**Suggestion: overrule.** It records the verdict under the rule the owner
chose, and the finding stays because C still catches the naive mean.

## What each answer leads to

One small docs-only PR applies the answers: `docs/gap-map/spot-checks.csv`
(verdict, allowance and note), `docs/gap-map.md` (the batch 63d notes and
part 64's remark that the three calls stand as recorded),
`docs/gap-map/scores.csv` and the totals, the draft findings (142 and 143
written, 127 rewritten, all with the checklist steps they have), and
`docs/status.md`. A "keep" changes nothing but a line in `docs/status.md`.
No dataset, tolerance or expected failure changes in any case: these rows
have no dataset yet.

## Method

Scratch programs outside the repository (rule 6), not committed: a Rust
binary depending on statrs 0.19.1, u-numflow 0.17.0 and scirs2-signal
0.6.6 (exact versions, as pinned in `docs/gap-map/rust-match.csv`;
scirs2-signal with `default-features = false`), Rust 1.97.0, and Python
scripts in the pinned reference environment (mpmath 1.4.1, SciPy 1.18.1,
NumPy 2.5.4). References: mpmath at 50 or 60 digits from the definitions
above; for `detrend`, the exact mean from integer arithmetic on the exact
doubles. The long `detrend` scans used a Python copy of the crate's
left-to-right mean; it equals scirs2-signal's output bit for bit on
finding 127's input (r[0] = -1.99683915078639984, as recorded in the
finding) and on four long arrays (offset 1e12 with n = 1e5, 1e6 and 1e7;
offset 1e8 with n = 1e7). The `logit` scan's statrs values came from
statrs itself and equal `ln(p / (1 - p))` in Python at all 3,581 points.
Nothing went to any other project.
