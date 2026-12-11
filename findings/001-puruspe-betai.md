# 001: puruspe::betai wrong for large a and b and near its switch point, and inaccurate everywhere

- **Crate / version:** puruspe 0.4.4
- **Severity:** high (silently wrong answers: 0 instead of 0.5, 1.0 instead of
  3.4e-14, 3% off), plus a low-severity accuracy loss at most other points
- **Status:** approved by owner (2026-10-14; extended scope re-confirmed the
  same day). Root cause diagnosed and a fix prepared (milestone 3). A random
  spot-check before submission showed that bug 3 also gives wrong answers at
  ordinary parameters (a, b <= 3000), and that the first fix for it lost
  accuracy for small b; the fix was revised (milestone 3 follow-up). Wider
  scope confirmed by owner (2026-10-14). Fixed in `crates/puruspe-fix`, all
  bugs and every grid point, by the combined patch
  `fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch`
  (Milestone 5, part 60, 2026-12-11; section "Fix"). Not submitted: nothing
  goes upstream until the project is finished and tested (owner's decision).
- **Affected inputs:** the exact lists are `BETAI`, `BETAI_LARGE` and `BETAI_SWITCH` in
  `crates/check-puruspe/src/expected.rs`, the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md); tolerance 5e-13 since the owner tightened it on 2026-12-11 (1e-12 before) on
  `betainc` and `betainc_switch`, 1e-12 on `betainc_large`.
  - `reference/data/betainc.jsonl`: 342 of 639 points.
  - `reference/data/betainc_large.jsonl` (a, b > 3000, added in milestone 3;
    extended to 30 standard deviations in Milestone 5, part 57):
    **all** 208 points.
  - `reference/data/betainc_switch.jsonl` (small b with x near 1, and points
    between two candidate switch points; added in the milestone 3 follow-up):
    172 of 186 points.
  1. **Wrong answers** (213 points of `betainc` and `betainc_large`, 66 of
     `betainc_switch`).
     - **Every** input with both a and b above 3000 that is not exactly 0 or 1
       gives 0 or -0, including I_x(a, a) at x = 1/2 (true: 0.5). On the grid:
       I_x(1e4, 1e4) for x in {0.5, 0.7, 0.9, 0.99}, and all 208 points of
       `betainc_large` (a, b in {3001, 5000, 2e4, 1e5}, x from 30 standard
       deviations below the mean to 30 above).
     - I_0.9(1e4, 1e3) is 3.1% low.
     - Continued-fraction branch (a or b <= 3000), on the wrong side of the
       mean (bug 3): results near 1 where the true value is tiny, e.g.
       I_0.41683(1000, 1000) = 1.0 (true: 3.4e-14) and I_0.6(1000, 500) = 1.05
       (true: 4.8e-8); and, for b < 2 with x close to 1, results far too low,
       e.g. I_x(1, 0.5) = 0.197 at x = 0.9999999999 (true: 0.99999, from the
       closed form 1 - sqrt(1 - x)) and I_0.99999999(50, 0.2) 2% low. On
       `betainc_switch`: 66 points off by more than 1e-6 (60 with small b,
       6 between the switch points). The `betainc` grid has only one such
       point, (1e4, 1e3, 0.9) above.
  2. **Accuracy loss** (337 points of `betainc`): relative errors from 5e-13 up
     to 5.7e-10, at every parameter size on the grid, including a = b = 0.1.
     By max(a, b): 0.1 to 10: up to 3e-11; 100: up to 6e-11; 1000 and 1e4: up
     to 5.7e-10. SciPy's worst error on the same grid is 1.6e-13 (on
     `betainc_large` 1.5e-13 within 10 standard deviations and 9.1e-13 at
     30; 5.9e-14 on `betainc_switch`). On `betainc_switch`, 106
     more points have errors between 5e-13 and 1e-6. Eight of these points
     (6 of `betainc` at a, b <= 100, errors 5.7e-13 to 9.4e-13; 2 of
     `betainc_switch` at a = 1000 and 1e4 with b = 0.05, 5.4e-13 and
     6.2e-13) were added to the lists when the tolerance was tightened; they
     are the same accuracy loss, below the old tolerance. The combined patch
     passes them.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    // I_{1/2}(a, a) = 1/2 exactly, by the symmetry I_x(a, b) = 1 - I_{1-x}(b, a).
    println!("{:?}", puruspe::betai(1e4, 1e4, 0.5)); // 0.0, should be 0.5
    println!("{:?}", puruspe::betai(3001.0, 3001.0, 0.5)); // 0.0, should be 0.5
    println!("{:?}", puruspe::betai(1e4, 1e4, 0.7)); // -0.0, should be 1.0 (to double precision)
    println!("{:?}", puruspe::betai(1e4, 1e3, 0.9)); // 0.000596..., should be 0.000615...
    println!("{:?}", puruspe::betai(1e3, 500.0, 0.6)); // 1.0536151685808233, should be 4.796...e-8
    // I_x(1, b) = 1 - (1 - x)^b, so this should be 1 - sqrt(1e-10) = 0.99999 (to 5e-12).
    println!("{:?}", puruspe::betai(1.0, 0.5, 0.9999999999)); // 0.19737493856728083
    println!("{:?}", puruspe::betai(1e3, 1e3, 0.5)); // 0.5000000000864451, should be 0.5
    println!("{:?}", puruspe::betai(0.1, 0.1, 0.5)); // 0.5000000000082913, should be 0.5
}
```

## Expected

| Input (a, b, x) | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| (1e4, 1e4, 0.5) | 0.0 | 0.5 | 0.4999999999999989 | 1.0 |
| (3001, 3001, 0.5) | 0.0 | 0.5 | 0.49999999999999967 | 1.0 |
| (1e4, 1e4, 0.7) | -0.0 | 1.0 | 1.0 | 1.0 |
| (1e4, 1e3, 0.9) | 0.0005960975545106217 | 0.000615295567297501 | 0.0006152955672975032 | 3.1e-2 |
| (1000, 1000, 0.41683333333333333) | 1.0000000000000344 | 3.444853881009224e-14 | 3.444853881009216e-14 | 2.9e13 |
| (1, 0.5, 0.9999999999) | 0.19737493856728083 | 0.9999899999995863 | 0.9999899999995863 | 0.80 |
| (1e3, 100, 0.9) | 0.14747917634280627 | 0.14747917625807305 | 0.1474791762580732 | 5.7e-10 |
| (1e3, 1e3, 0.5) | 0.5000000000864451 | 0.5 | 0.4999999999999992 | 1.7e-10 |
| (0.1, 0.1, 0.5) | 0.5000000000082913 | 0.5 | 0.4999999999999999 | 1.7e-11 |
| (0.1, 0.1, 0.01) | 0.32030825038093796 | 0.3203082503756263 | 0.3203082503756264 | 1.7e-11 |

## Root cause (milestone 3)

Three independent bugs cause the wrong answers; a fourth, separate issue
causes the accuracy loss. Each was confirmed by applying the changes one at a
time to a copy of the code and rerunning the reference data.

1. **Missing parentheses in the quadrature integrand** (`betaiapprox`, used
   when a and b both exceed `SWITCH` = 3000). puruspe computes
   `b1 * (1 - t).ln() - lnmuc` where Numerical Recipes (3rd ed., section 6.4)
   has `b1 * ((1 - t).ln() - lnmuc)`. The exponent is too small by
   (b1 - 1) ln(1 / (1 - mu)), about 6900 at a = b = 1e4 and still about 2080
   at a = b = 3001, so every term underflows to 0 and the integral is 0. This
   alone explains the 0 results.
2. **Branch chosen by the sign of an underflowed value.** `betaiapprox` returns
   `1 - ans` if `ans > 0` and `-ans` otherwise; the sign of `ans` is meant to
   say whether x is above the mean. When the tail integral underflows to +0
   (always, given bug 1; and legitimately far in the upper tail, e.g.
   I_0.7(1e4, 1e4), 57 standard deviations out), the result is -0 instead
   of 1. Choosing the branch by `x > mu` fixes it. Numerical Recipes has the
   same flaw.
3. **Wrong continued-fraction switch point** (`betai`). puruspe evaluates the
   continued fraction for I_x(a, b) when `x < (a + 1) / (a + 2b)`, and the one
   for 1 - I_(1-x)(b, a) otherwise. Numerical Recipes uses
   `(a + 1) / (a + b + 2)`, below which the fraction converges rapidly. At
   (1e4, 1e3, 0.9) puruspe's switch is 0.833, so it evaluates the second form,
   whose fraction at x' = 1 - 0.9 lies outside its good region (x' < 0.091).
   There the evaluation is numerically unstable: the fraction's value in
   double precision is 1.5e-6 off at x' = 0.1 and 1.9e-5 off at
   x' = 1 - 0.9, two ulps away (mpmath at 50 digits as the reference). The
   1.9e-5 error in the complement is 3.1% of the small result. With the
   Numerical Recipes switch the direct fraction converges in 27 terms and
   the result is within 1.8e-10.

   The random spot-check (below) showed this is one side of a wider
   problem. Both points are close to the mean a / (a + b), and each fraction
   goes wrong on the far side of it. puruspe's switch lies below the mean
   when 1/a + 1/b < 1 (for example a, b > 2), so the complement's fraction
   is used too early: up to a factor of 1e37 off at (2900, 2900, 0.4167),
   1.0 instead of 1.2e-37. Otherwise (for example b < 1) it lies above the
   mean, and above 1 when b < 1/2, so the direct fraction is used all the
   way to x = 1: I_x(1, 0.5) at x = 0.9999999999 is 0.197 instead of
   0.99999. **Fix 3 (revised):** switch at the mean, `x < a / (a + b)`, as
   Boost.Math's `ibeta_imp` does for a, b >= 1.
4. **Accuracy loss: the prefactor.** I = exp(lnΓ(a+b) - lnΓ(a) - lnΓ(b) +
   a ln x + b ln(1-x)) times a fraction or an integral. puruspe's `ln_gamma` is
   a 7-term Lanczos fit (g = 5) whose absolute error is 0.4e-11 to 2e-11
   for arguments up to 10, 1e-10 at 100 and about 2e-10 from 1e3 to 2e4
   (measured against glibc's `lgamma`); that error passes directly into the
   result's relative error, and is magnified by (1 - I)/I when a small I is
   computed as 1 - (complement). Replacing `ln_gamma` by glibc's `lgamma` in
   the first version of the fix brings the failures on `betainc` from 327 to 30 (worst
   1.05e-10) and on `betainc_large` from 112 to 100 (worst 3.4e-10). The
   rest is the cancellation the tolerance reason describes: at a = 1e5 the logarithms are
   of order 1e6, whose rounding alone costs about 2e-10. Removing it needs a
   different prefactor (e.g. Boost's Lanczos-ratio `ibeta_power_terms`), which
   is beyond a minimal fix. `gammp` ([002](002-puruspe-gammp.md)) shares
   `ln_gamma` and shows the same floor. Fixed by 0002 (`ln_gamma`) and 0003
   (the prefactor), below; what is left is rounding in the continued
   fraction itself, at 13 points with one very small parameter and x close
   to the mean.
5. **The quadrature's fixed nodes in the far tails** (found in Milestone 5,
   part 57). `betaiapprox` integrates from x to 10 standard deviations past
   the mean with 18 fixed Gauss-Legendre nodes. Far from the mean the
   integrand falls by many orders of magnitude across that interval, and
   the nodes no longer resolve it: with an exact prefactor the result is
   still 9.1e-4 off at 30 standard deviations, (3001, 2e4, 0.0638), and
   1.5e-6 at (5000, 5000, 0.35). Beyond about 5 standard deviations the
   continued fraction converges in a few dozen terms, so 0003 uses it
   there. The random check's 7 points "off by up to 4.8e-6 with results
   below 1e-115" (history, below) were this, not bug 4.

## Fix

Patch 0001 (in git history, commit `ab6e5b7`; since part 60 part of [the combined patch](../fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch))
fixes bugs 1 to 3 (three lines) and adds a regression test to puruspe's
`tests/beta_test.rs` that fails before and passes after (and also fails
with the first version of fix 3). It applies to puruspe 0.4.4 and to
upstream `main` (commit `f3eb94b`, same file). Not submitted: held until the
project is finished and tested, then needs the owner's approval.

Verified here as `puruspe_fix::betai` (crate `crates/puruspe-fix`, a verbatim
copy of the patched items, kept identical by `scripts/check_fixes.py`); report
[reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md):

| Dataset | puruspe 0.4.4: failing points, worst | with 0001: failing points, worst | with 0001 and 0002: failing points, worst |
|---|---|---|---|
| `betainc` (639) | 336, 1.0 (wrong answers) | 321, 1.8e-10 | 26, 3.5e-11 |
| `betainc_large` (144) | 144, 1.0 (wrong answers) | 112, 4.1e-10 | 97, 3.4e-10 |
| `betainc_switch` (186) | 170, 8.6e36 (wrong answers) | 144, 3.0e-9 | 50, 2.7e-10 |

With 0003 (Milestone 5, part 57; `betainc_large` now has 208 points, out
to 30 standard deviations):

| Dataset | puruspe 0.4.4 | with 0001 and 0002 | with 0001 to 0003 |
|---|---|---|---|
| `betainc` (639) | 336, 1.0 | 26, 3.5e-11 | 1, 2.1e-12 |
| `betainc_large` (208) | 208, 1.0 | 129, 2.4e-3 | 0, 3.0e-13 |
| `betainc_switch` (186) | 170, 8.6e36 | 50, 2.7e-10 | 12, 5.0e-11 |

No wrong answers remain. The 13 remaining failures are listed in
`FIX_BETAI` and `FIX_BETAI_SWITCH` in `crates/check-puruspe/src/expected.rs`
(see Fix 0003 below for their cause). With 0001 alone, the worst point,
(1e5, 0.01, 0.99999999), had I = 0.061 computed as 1 - 0.939: the
prefactor's 2e-10 error at a = 1e5, magnified 15-fold. puruspe 0.4.4 is
1.7e-6 off there; the direct fraction is not usable that far above the
mean.

**Fix 0002 (Milestone 5, part 56, 2026-12-10).**
Patch 0002 (in git history, commit `ab6e5b7`; since part 60 part of [the combined patch](../fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch)),
applied on top of 0001, replaces `ln_gamma` (finding
[033](033-puruspe-ln-gamma.md)) by one that is within a few ulps, which
removes the Lanczos fit's 1e-11 to 2e-10 from the prefactor (last column
above; no point fails that passed before). The 173 remaining failures are
the prefactor's own rounding, which the tolerance reasons describe: its
logarithms (up to 2.8e4 on `betainc` and 1.1e6 at a = 1e5) are rounded
separately before the exponential. The worst are now 3.5e-11 at
(1e4, 0.1, 0.99999), 3.4e-10 at a = b = 1e5 and 2.7e-10 at (1e5, 0.02,
0.99999999). CI bounds the worst error per dataset at 5e-11, 4e-10 and
3.5e-10 (2.5e-10, 5e-10 and 3.5e-9 with 0001 alone). The prefactor is the
subject of Milestone 5, part 57. The random 20,000-point check above was
made with 0001 alone; it is redone for the revised patch in part 60.

**Fix 0003 (Milestone 5, part 57, 2026-12-10).**
Patch 0003 (in git history, commit `ab6e5b7`; since part 60 part of [the combined patch](../fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch)),
applied on top of 0001 and 0002, forms the prefactor x^a (1 - x)^b / B(a, b)
as R(a) R(b) / R(c) exp(-(a g(d / a) + b g(-d / b))), with c = a + b,
d = c x - a, R(z) = z^z e^-z / Gamma(z) and g(t) = t - ln(1 + t): every term
is of the size of the result's logarithm, so nothing large is rounded
(DiDonato and Morris, ACM TOMS 18 (1992) 360-373, BRCOMP and RLOG1; Temme,
Special Functions (1996), section 11.3; the idea of Boost.Math's
`ibeta_power_terms`; no code copied). The quadrature's integrand and scale
factor are written the same way, and for a, b > 3000 the quadrature is used
only within 5 standard deviations of the mean (bug 5). The patch adds four
regression inputs to puruspe's tests and tightens their tolerance from 1e-9
to 1e-11. Results in the second table above; no point fails that passed
before. CI bounds the worst error per dataset at 3e-12, 4e-13 and 6e-11.

- **The prefactor** is now within 2.7e-16 of mpmath at every remaining
  failing point, and `rgamma_scaled` (R) within 2.4e-16 below 1/2 and from
  10 on, 4.5e-15 between (3000 points from 1e-300 to 1e15).
- **What is left** is rounding in the continued fraction itself, for one
  very small parameter with x close to the mean: (0.1, 1e4, 1e-5) on
  `betainc` and 12 points with a = 7458 to 1e5, b = 0.01 to 0.5 and x near 1
  on `betainc_switch`. At 6
  of them the old prefactor's error had partly offset it, so their error
  grew (largest 5.0e-11 at (1e5, 0.05, 0.999999), was 4.1e-11; two,
  (1e4, 0.05, 0.9999) and (1e4, 0.5, 0.9999), now fail at 1.3e-12). A
  series for the complement, as Boost uses for small b, is a candidate for
  a later part.
- **Random check** (6000 points, Python random.Random(20261257); a, b
  log-uniform from 0.01 to 1e5; x uniform, near the mean, or within 1e-6 of
  0 or 1; mpmath at 40 digits): where a or b <= 3000, worst 1.3e-11 and 71
  points above 1e-12 (with 0001 and 0002: 4.1e-10 and 801); where both
  exceed 3000, worst 1.4e-13 and none above 1e-12 (1.4e-5 and 90).
- **Not covered by the grid:** a, b above 1e5, and non-integer a, b above
  3000 (on the grid a + b is always exact). A one-off check at
  a = 1e9 + 0.1, b = 3001.3 found errors up to 4.5e-10 within 3 standard
  deviations of the mean, from the rounding of the quadrature's nodes next
  to x = 1 (0.4.4 with 0001 and 0002: 3.5e-6). The correction for the
  rounding of a + b in the quadrature matters only there (4.4e-15 at the
  mean with it, 1.4e-9 with its sign flipped), so no reference point tests
  it; `.cargo/mutants.toml` says so. Extending the grid is left to a later
  part.

**The combined patch (Milestone 5, part 60, 2026-12-11).** The five patches
are now one,
[fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch](../fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch)
(the series of five is in git history, commit `ab6e5b7`; the sections above
keep their numbers). Besides folding them together it fixes what Fix 0003
left, the continued fraction's rounding for one small parameter:

- **Where.** For a >= 15, b <= 3000 and x >= 1/2 (and the mirror case
  b >= 15, a <= 3000, x <= 1/2), the new `betai_small_b` forms the smaller
  of I and 1 - I as a sum of positive terms instead of the continued
  fraction. At or above the mean, 1 - I = I_(1-x)(b, a) comes from the
  series DLMF 8.17.8, whose terms shrink from the start there. Below it, b
  is split as b0 + n with 0 < b0 <= 1, and DLMF 8.17.21 (DiDonato and
  Morris, ACM TOMS 18 (1992) 360-373, BUP) adds n positive terms to
  I_x(a, b0), which comes from their asymptotic expansion BGRAT (same
  paper, section 9). The terms are summed from the largest down, so the
  smallest underflow harmlessly. Only the published formulas are used; no
  code is copied. Choosing 3000 (the existing switch to the quadrature) as
  the limit on b was best of 1, 40, 300 and 3000 on the random points
  below.
- **Grid.** No point fails: worst 1.1e-13 on `betainc` (was 2.1e-12),
  3.0e-13 on `betainc_large` (unchanged) and 1.7e-14 on `betainc_switch`
  (was 5.0e-11). CI now bounds the worst error per dataset at 2e-13, 4e-13
  and 2e-14, and `FIX_BETAI` and `FIX_BETAI_SWITCH` are gone.
- **Random check, redone** (20,000 points, the seed-2 inputs of the
  switch-rule comparison below: a, b log-uniform from 0.01 to 1e5; x
  uniform, within 5 standard deviations of the mean, or within 1e-6 of 0
  or 1; mpmath's continued fraction at 50 digits):

  | Points | puruspe 0.4.4: above 1e-12, worst | five patches: above 1e-12, worst | combined patch: above 1e-12, worst |
  |---|---|---|---|
  | a or b <= 3000 (18,942) | 8,870, 1.3e136 | 206, 1.1e-10 | 0, 3.0e-13 |
  | both above 3000 (1,058) | 722, 1.0 | 0, 1.0e-13 | 0, 9.5e-14 |

  The worst point, (1290.9, 1539.9, 0.18624), is continued-fraction
  rounding next to neither 0 nor 1 that the five patches had too (3.0e-13
  there); only 2 points are above 2e-13. 22 points are more than 10 times
  less accurate than with the five patches, all at most 8.7e-14. On 5,000
  more (seed 3, a and b up to 1e8) the worst is 1.2e-13 where a or
  b <= 3000 (five patches: 2.2e-8, 322 points above 1e-12) and 8.5e-14
  where both exceed 3000 (8.4e-11). On 9,348 points with b from 1e-4 to 1
  and a from 15 to 1e7, x close to 1 (below the grid's smallest b), the
  worst is 2.7e-13 (five patches: 4.8e-3).
- **Off the grid, a and b above 3000 and not whole numbers.** The
  quadrature placed its nodes in x, and next to x = 1 those round. It now
  places them in e = (a + b) t - a, which is exact where it matters. On
  340 points within 5 standard deviations of the mean with a and b from
  3000 to 2e9, not whole numbers, the worst is 5.8e-14 (five patches:
  1.4e-10). At a = 1e9 + 0.1, b = 3001.3 the error was up to 4.5e-10 and
  is now 1.0e-14 to 5.7e-14; the correction for the rounding of a + b
  matters there (9.8e-11 to 4.0e-9 with its sign flipped), which a new
  regression input in the patch now tests.
- **Regression inputs.** The patch adds 10 inputs with one small parameter
  to puruspe's `tests/beta_test.rs` (tolerance 1e-13), among them
  (1e5, 0.05, 0.999999) (five patches 5.0e-11, now 1.6e-16) and the two
  that failed at 1.3e-12, and tightens the earlier table's tolerance from
  1e-11 to 1e-12 (largest error left 3.0e-13).

### History: the first fix 3 and the random spot-checks

The first version of fix 3 (milestone 3) used Numerical Recipes' switch
`(a + 1) / (a + b + 2)`. It removed the wrong answers, but it lies below
the mean when b < a, so for small b and x close to 1 a small I came from
1 - (a value close to 1). A random spot-check before submission
(2026-10-14; 5,000 points) found it up to 1.8e-8 off there, against
2.4e-10 for 0.4.4; worst points, with mpmath:

| (a, b, x) | 0.4.4 error | first fix | revised fix |
|---|---|---|---|
| (73256.2, 0.01866, 0.9999945374) | 2.4e-10 | 1.8e-8 | 1.0e-11 |
| (58386.6, 0.01965, 0.9999866779) | 1.1e-10 | 1.5e-8 | 2.3e-10 |
| (97698.9, 0.0166, 0.9999973151) | 1.8e-10 | 1.0e-8 | 2.1e-10 |
| (7457.77, 0.02365, 0.9998657733) | 3.2e-11 | 5.9e-9 | 2.8e-11 |
| (15.766, 0.01229, 0.9565398173) | 1.8e-11 | 3.7e-9 | 1.8e-11 |

The first two columns are from the spot-check's full-precision inputs; the
revised fix's errors are at the inputs as quoted (now points of
`betainc_switch`), where 0.4.4 has the same errors. The grid had no b
below 0.1, so CI did not see it.

The follow-up added `betainc_switch` and compared four switch rules on
20,000 new random points (a, b log-uniform in 1e-2..1e5; x uniform, near
the mean, or within 1e-6 of 0 or 1; seed 2). Each was compared with SciPy,
and every difference above 1e-9 where a or b <= 3000 re-checked with mpmath
at 50 digits (550 points), as were the 7 above 1e-9 where both exceed 3000.
Of the 18,991 points with a or b <= 3000, 3,342 have results below 1e-300,
where SciPy itself is unreliable; the table counts the other 15,649:

| Switch rule | points off by > 1e-6 | > 1e-9 | worst |
|---|---|---|---|
| 0.4.4: (a + 1) / (a + 2b) | 414 | 783 | 5e113 |
| first fix: (a + 1) / (a + b + 2) | 0 | 127 | 1.1e-8 |
| larger of the two | 146 | 304 | 0.47 |
| **revised fix: a / (a + b)** | **0** | **2** | **1.1e-9** |

With the revised fix, 44 points are more than 10 times less accurate than
in 0.4.4, all with b < 0.12 and x > 0.993, worst 7.2e-10 (was 4.3e-11):
past the mean, a small I is computed as 1 - (complement), as above. Where
a and b both exceed 3000 (1,009 points; quadrature, untouched by fix 3), 7
points are off by more than 1e-9, up to 4.8e-6, all with results below
1e-115 where 0.4.4 returned 0: the prefactor's error grows with the size of
its terms there (bug 4).

## Notes

The true values rely on the identity I_{1/2}(a, a) = 1/2 where it applies, and
otherwise on the generator's positive-term series (DLMF 8.17.8), which is
tested against `mpmath.betainc` and the exact binomial sum DLMF 8.17.5
(`reference/tests/test_functions.py`). SciPy agrees with mpmath at every point.
