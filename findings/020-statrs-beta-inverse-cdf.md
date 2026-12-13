# 020: statrs Beta inverse_cdf panics, loops forever, and gives wrong small quantiles

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Beta`, method
  `inverse_cdf` of `ContinuousCDF`, which calls
  `statrs::function::beta::inv_beta_reg`)
- **Severity:** high (an endless loop; silently wrong answers, off by up to
  a factor of 1.7e188 for small quantiles; a panic for every p below about
  1.5e-162)
- **Status:** approved (Claude, checklist complete, 2026-10-15). Fixed in `crates/statrs-fix` by
  patch 0006 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch))
  (Milestone 7, part 78, 2026-12-13; section "Fix"). Not submitted:
  nothing goes upstream without the owner's approval.
- **Affected inputs:** 479 of 1620 points of
  `reference/data/betaincinv.jsonl` (tolerance 2e-13); the exact list is
  `BETA_PPF` in `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). By cause
  (section "Root cause"):
  1. **p below about 1.5e-162** (161 points: p = 5e-324 and 1e-300 for every
     a, b; the 162nd, a = 1, b = 2, p = 5e-324, is tagged
     `unstable-reference`): the call **panics** with "called
     `Result::unwrap()` on an `Err` value: XOutOfRange", in release and
     debug builds alike.
  2. **Endless loop in the far tails** (7 points): p = 1e-100 with
     (a, b) = (100, 2), (1000, 0.1), (1000, 2), (1000, 5), (1e4, 0.1),
     (1e4, 2), (1e4, 5). The harness records "no result within 5 s"
     (`Check::run_with_time_limit`); checked for 60 s.
  3. **Small quantiles wrong** (109 points, off by more than 1e-3): every
     true quantile here is below 4.6e-14. For 9 of them it is below the
     smallest double (0) and the crate returns about 5e-17; for the other
     100 the crate is off by 1.2e-3 up to a factor of 1.7e188 (1.3e-16
     instead of 7.9e-205 at a = 0.5, b = 1e4, p = 1e-100).
  4. **Smaller quantiles inaccurate** (16 points, 1.1e-8 to 1.9e-4): true
     quantiles from 6.1e-15 to 3.3e-4, e.g. 1.9e-4 at a = 0.5, b = 1e4,
     p = 1e-5 (x = 7.85e-15).
  5. **Small errors** (186 points, 2.0e-13 to 5.8e-9): mostly
     [finding 019](019-statrs-beta-cdf.md)'s error in `beta_reg`, which
     the Newton iteration inverts, plus the stopping rule of item 4.

`inv_beta_reg` is a port of special's `inv_inc_beta` (its source says so)
and has the same counts for items 1 to 4 as
[finding 015](015-special-inv-inc-beta.md), which has the detailed
analysis; all 293 such points are also in that finding's list. Only the
symptom of item 1 differs (special loops forever in a release build). `StudentsT::inverse_cdf` uses the same function
([finding 011](011-statrs-students-t-inverse-cdf.md)), and so does
`FisherSnedecor::inverse_cdf`, which adds its own loss in the upper tail
([finding 022](022-statrs-fisher-snedecor-inverse-cdf.md)).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Beta, ContinuousCDF};
use std::{sync::mpsc, thread, time::Duration};

/// The x with I_x(a, b) = p. Runs on its own thread: some calls never return.
fn inverse_cdf(a: f64, b: f64, p: f64) -> Result<f64, &'static str> {
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || tx.send(Beta::new(a, b).unwrap().inverse_cdf(p)));
    match rx.recv_timeout(Duration::from_secs(60)) {
        Ok(x) => Ok(x),
        Err(mpsc::RecvTimeoutError::Timeout) => Err("no result within 60 s"),
        Err(mpsc::RecvTimeoutError::Disconnected) => Err("panicked"),
    }
}

fn main() {
    println!("{:?}", inverse_cdf(2.0, 1.0, 1e-300)); // should be 1e-150 (= p^(1/a))
    println!("{:?}", inverse_cdf(1000.0, 2.0, 1e-100)); // should be 0.7900887907081466
    println!("{:?}", inverse_cdf(0.5, 0.1, 1e-10)); // should be 3.2053074662075163e-19
    println!("{:?}", inverse_cdf(0.1, 0.1, 1e-100)); // should be 0 (true value about 1e-997)
    println!("{:?}", inverse_cdf(0.5, 1e4, 1e-5)); // should be 7.854177986380854e-15
    println!("{:?}", inverse_cdf(2.0, 1e4, 0.01)); // should be 1.485462097727329e-5
    println!("{:?}", inverse_cdf(1e4, 0.1, 0.5)); // should be 0.999999940658221
}
```

This is the program that was run. In release and debug mode alike it
prints the panic message and `Err("panicked")`, then
`Err("no result within 60 s")`, then the values of the "Crate" column
below.

## Expected

| a | b | p | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|
| 2 | 1 | 1e-300 | panic | 1e-150 | 1e-150 | no result |
| 1000 | 2 | 1e-100 | never returns | 0.7900887907081466 | 0.7900887907081466 | no result |
| 0.5 | 0.1 | 1e-10 | 1.3528601681509346e-16 | 3.2053074662075163e-19 | 3.205307466207515e-19 | 421 |
| 0.1 | 0.1 | 1e-100 | 5.549463863810121e-17 | 0 (about 1e-997) | 2.225073858507201e-308 | 2.5e291 (relative to 2.2e-308) |
| 0.5 | 1e4 | 1e-5 | 7.852715029998704e-15 | 7.854177986380854e-15 | 7.854177986380854e-15 | 1.9e-4 |
| 2 | 1e4 | 0.01 | 1.485462106399717e-5 | 1.485462097727329e-5 | 1.4854620977273294e-5 | 5.8e-9 |
| 1e4 | 0.1 | 0.5 | 0.9999999457720979 | 0.999999940658221 | 0.999999940658221 | 5.1e-9 |

Second opinion: as in finding 015 (the same rows): SciPy
(`scipy.special.betaincinv`) agrees with mpmath within 4.6e-16 at every row
except (0.1, 0.1, 1e-100), where the lower-tail power law gives a quantile
of about 1e-997, 0 as a double, and SciPy's 2.2e-308 is also wrong; at
(2, 1, 1e-300) the closed form x = p^(1/a) (tested in
`reference/tests/test_functions.py`) gives 1e-150.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the `betaincinv` dataset of finding 015: mpmath at
   50 and 100 digits round to the same double; the quantile (Newton's
   method on log I in s = log(x / (1 - x)) with the continued fraction) is
   tested by I(x) = p with the independent positive-term series and against
   closed forms for b = 1, a = 1 and a = b = 1/2 in
   `reference/tests/test_functions.py`.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random points (Python `random.Random(20261015)`), drawn
   as in finding 015: a, b = 10^u with u uniform in [-1, 5]; p = 10^v with v
   uniform in [-320, log10(1/2)] for half the points (5e-324 where that
   rounds to 0) and p uniform in (0, 1) for the other half; each rounded to
   6 significant digits; mpmath at 50 and 100 digits (they agreed at all
   3,000). Each call ran in its own process (release build) with a 2 s
   limit. 1,552 fail (52%):
   - 748 panic: exactly the 748 points with min(p, 1 - p) below
     2^-537.5 = 1.5e-162;
   - 56 never return, all with p <= 2.0e-30 and max(a, b) >= 88.6;
   - 220 off by more than 1e-3, all with true quantiles below 1.6e-7;
   - 48 off by 1e-8 to 7.0e-4 (e.g. 7.0e-4 at a = 11.0136, b = 27.0904,
     p = 1.6626e-136, x = 7.2e-14);
   - 480 off by 2e-13 to 8.7e-9.
5. **Root cause** (confirmed with a copy of `inv_beta_reg`, scratch, not
   committed, that calls statrs's own `beta_reg`, reproduces
   `Beta::inverse_cdf` bit for bit at all 1,619 untagged grid points and
   can switch the pieces below). `inv_beta_reg` is AS 64 / AS 109 with the
   AS R83 stopping rule, as in finding 015, whose analysis applies line for
   line:
   - **Start value NaN** (item 1): the start uses
     `(-(x * x).ln()).sqrt()`, and x * x underflows to 0 for x below
     2^-537.5, so the start is NaN; `p.clamp(0.0001, 0.9999)` keeps the NaN,
     and `beta_reg(a, b, NaN)` panics because it unwraps
     `checked_beta_reg`'s `XOutOfRange` error (special's `inc_beta` loops
     instead). With the start computed as `(-2.0 * x.ln()).sqrt()` the copy
     has no panics left, on the grid or off it.
   - **Endless step loop** (item 2): the Newton step multiplies by the
     reciprocal of the beta density,
     `exp(ln_beta + (1 - a) ln p + (1 - b) ln(1 - p))` at the current
     iterate p, which overflows far in the tail of a large parameter; the infinite step is
     divided by 3 until its factor underflows, the step becomes NaN, and
     there is no iteration limit. With the start fixed, 48 grid points (and
     192 random points) end in this loop, as in finding 015.
   - **Absolute stopping rule** (items 3 and 4, and the near-1 cases of
     item 5): the iteration stops when the squared step or the squared
     residual is below `acu`, at least 1e-30, an absolute test; the start is
     clamped to at least 1e-4, and Newton's method in x reaches tiny
     quantiles only slowly. With the start fixed and a relative stopping
     test (at most 200 steps) the copy still has 141 grid points off by more
     than 1e-3, so both the stopping rule and the iteration in x limit
     small quantiles.
   - **`beta_reg`'s error** (item 5): for 113 of the 186 small errors the
     error is within a factor of 5 of finding 019's error of `cdf` (or
     `sf` for p > 1/2) at the true quantile divided by the condition number
     x f(x) / p. The others are quantiles near 0 or 1 with b or a small
     (e.g. 5.1e-9 at a = 1e4, b = 0.1, p = 0.5, x = 0.99999994), where the
     absolute stopping rule ends the iteration early.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 135 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Beta` | `inverse_cdf(cdf(x))` round trip | 135 (4 added on 2026-12-11, Milestone 6 part 65: the round trip allows for the cdf's tolerance, which went from 1e-12 to 5e-13, so the allowed interval narrowed; at x = 1e-20 with (a, b) = (0.1, 1000), (0.5, 1e4) and (5, 1000) statrs returns 3.9e-17 to 3.3e-15 where the interval ends at 1e-20, and at a = 5, b = 1000, x = 0.00276 it is 3.8e-11 above the interval) | `PROPERTIES_BETA` |


## Fix

Milestone 7, part 78 (2026-12-13): patch 0006 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch))
replaces `inv_beta_reg` with `inv_beta_reg_odds(a, b, p)`, the method of the puruspe fix's `invbetai`
(Milestone 5, part 59) written again for statrs: it returns the root x,
1 - x and s = ln(x / (1 - x)), each to full relative accuracy. Below the
median it solves I_x(a, b) = p, at or above it I_y(b, a) = 1 - p (exact
there), so the smaller tail is always the one matched (DiDonato and
Morris, ACM TOMS 18 (1992) 360-373). Where (a + b) x <= 1e-17 the tail is
x^a / (a B(a, b)) to 1e-17 (the series DLMF 8.17.8), so the root comes in
closed form from logarithms and stays exact where x underflows. Elsewhere
it takes at most 200 bounded Newton steps on ln I - ln p in s, carrying x
and 1 - x together, inside a bracket that bisection in s keeps (ln I is
concave in s, because the density of s is log-concave), and stops at an
ulp of 1 in s. Below 1e-290 the logarithm of the tail comes from the
continued fraction and its prefactor separately. The start is upstream's
AS 64 / AS 109 code computed in s, with sqrt(-2 ln p) in place of
sqrt(-ln(p^2)). This removes the panic below
p = 1.5e-162 (item 1), the endless loop (item 2: no iteration limit and a
density that overflowed in the step) and the absolute stopping test with
the clamped start (items 3 to 5; patches 0003 and 0004, parts 75 and 76,
had already fixed the `beta_reg` error that item 5 also inverts). Verified as
`statrs_fix::distribution::Beta::inverse_cdf`
([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): no point
of `betaincinv` is crate wrong; worst relative error 7.9e-14 on 1620
points (a = 1, b = 2, p = 1e-300), and CI asserts it stays below the bound
in `crates/check-statrs-fix/src/verify.rs`. All 479 points of this finding
are cleared (`BETA_PPF`), and the 135 `Beta` round trips of the property
checks pass. Off the grid, 1,200 random points (Python `random.Random(78001)`), 400 each
for the beta, F and t quantiles; shapes and degrees of freedom spread on a
log scale from 0.05 to 3e5 (t: to 1e7), p from 1e-300 to 1 - 1e-15 with
half above 0.5) were judged by mpmath (`reference`'s
`_mp_betaincinv_logit` at 40 digits): worst beta 1.3e-13 (a = 0.79,
b = 193, p = 5.9e-230, quantile 9.3e-293, where rounding ln x = -673 alone
costs 1.5e-13), F 6.4e-14, t 7.7e-14. `beta_t_f_quantiles_beyond_the_grid`
in `crates/check-statrs-fix/src/verify.rs` keeps cases with shapes to 1e6,
shapes and degrees of freedom to 1e-3, infinite degrees of freedom,
location and scale, and `try_inverse_cdf`. At the median of
a = b = 1e-3 the quantile moves by about 1000 times the relative change of
the cdf (one ulp of p moves it by 1.1e-13), so there it is within 8 ulps of
p (2.3e-13), which is the cdf's own few ulps of error multiplied.
Mutation testing (CI) led to 30,000 more off-grid quantiles (seed 78002,
shapes and degrees of freedom from 1e-3 to 1e8, p from 5e-324 to
1 - 1.2e-16), 3,736 of them judged by mpmath. They showed a bug in the
first version of the patch: where the small one of x and 1 - x is in the
small-x region but p is the larger tail (Student's t below 0.01 degrees of
freedom at p near 1/2, or a shape near 1e-3), the solver worked on the
other tail and lost the small side (t gave -inf for -9.1e180, an F
quantile of 1.95e-316 was off by 1.4e-5), and ln(a B(a, b)) lost digits
that the closed form divides by a (2.7e-12 at a = 8.4e-4). The patch now
takes the closed form for either side, with ln(a B(a, b)) for a <= 1/2
from ln Gamma(1 + a) and Stirling's formula; of the 3,736 points, 126 were
over 2e-13 before and 4 are now, all at shapes near 1e-3 and within 2.3
ulps of p (worst 3.1e-13, where one ulp of p moves the quantile by
1.4e-13). Property rerun: with statrs patched by 0001 to 0006, every
`inverse_cdf(cdf(x))` round trip of `Beta` (1,895 points),
`FisherSnedecor` and `StudentsT` passes or is a convention point, and no
`Beta`, `FisherSnedecor` or `StudentsT` property point fails.

A second mutation run (CI, 180 survivors) led to extreme shapes, and three
more bugs were fixed in the patch. A root so close to 1 that x rounds to 1
sent `beta_reg` to the wrong tail (it chose the tail from x < a / (a + b);
it now uses the sign of the exponent d, formed from the smaller of x and
1 - x), so `inv_beta_reg(1e15, 1e35, 0.7)` gave 1.1e-16 for
1.0000000166e-20. The stop for steps below 1e-8 that no longer shrink
fired far out in a tail, where each step only halves the distance
((1e30, 1e90, 1e-10) was off by 6e-10); it now needs the tail within a
factor e of p. Where the tail is below 1e-290 and p is not, the continued
fraction may not have converged and a Newton step from it went astray
((1e30, 1e120, 0.3) was off by 7e-7), so the step there is a bisection.
Also, with one shape above 1e290 the root comes from the gamma limit (x
below the smallest normal double), and `beta_cf`'s terms no longer
overflow to NaN with a shape above about 1e154 (the limit part 76 noted).
A third mutation run added tests near 1.7e308, which found `beta_reg`
NaN with a shape that large (2 b overflowed in the prefactor's exponent);
that is fixed too.
Verified accuracy: within 2e-13 of mpmath (or one ulp of p's effect) for
shapes 1e-3 to 1e8 at every p; for p >= 1e-10 the root brackets p in
`beta_reg` for shape pairs from 1e-75 to 1e285, 15 decades apart. Limit:
with a shape above about 1e9 and p below about 1e-200 the root can be
wrong (against the closed form for b = 1: 1e-12 at a = 1e10, far more
above 1e19); no dataset has such points. The new cases are in
`beta_t_f_quantiles_beyond_the_grid`.
