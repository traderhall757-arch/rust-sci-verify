# 067: statrs Binomial (and Bernoulli) pmf, ln_pmf and cdf lose digits, and return 1 for tiny p

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Binomial`,
  methods `pmf` and `ln_pmf` of `Discrete`, and `cdf` of `DiscreteCDF`;
  since 2026-12-01 also `statrs::distribution::Bernoulli::ln_pmf`, which is
  `Binomial(p, 1)`'s, section "Bernoulli")
- **Severity:** high (silently wrong answers: `pmf(0)` and `cdf(0)` return
  1 instead of 0.368 at n = 1e17, p = 1e-17; `ln_pmf(0)` returns 0 for every
  n when p < 1.1e-16; `pmf` is 3.1e-7 off at n = 1e8 and 4.9e-6 off near
  n = 1e9)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in
  `crates/statrs-fix` by
  [the combined patch](../fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch)
  (Milestone 7: `cdf` in parts 75 and 76, `pmf` and `ln_pmf` in part 79,
  2026-12-13; section "Fix"). Not submitted: nothing goes upstream without
  the owner's approval.
- **Affected inputs:** 197 of the 1222 points of
  `reference/data/binom_pmf.jsonl` (tolerance 2e-13), 213 of the 1222 points
  of `reference/data/binom_logpmf.jsonl` (tolerance 1e-13) and 7 of the 1222
  points of `reference/data/binom_cdf.jsonl` (tolerance 1e-12; the cdf's
  other 92 failures come from the incomplete beta function, finding 019).
  The exact lists are `BINOM_PMF`, `BINOM_LOGPMF` and `BINOM_CDF_ROUNDED` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Two causes
  (section "Root cause"):
  1. **1 - p is rounded before its logarithm is taken.** `ln_pmf(0)` is
     n ln(1 - p) with 1 - p rounded to a double: for p below 1.1e-16 that is
     ln(1) = 0 at every n (100% error, 22 grid points with p = 1e-300 and
     1e-20), and at p = 1e-10 it is 8.3e-8 off (11 points). `pmf(0)` is its
     exponential, so it returns exactly 1 where the true value is
     e^(-n p) roughly: 1e-12 off at n = 1e8, p = 1e-20 on the grid, and
     0.368 instead of 1 at n = 1e17, p = 1e-17 off the grid. `cdf` passes the
     same rounded 1 - p to the incomplete beta function, which on its own
     puts 7 points out of tolerance (n = 1e6 and 1e8, up to 1.2e-7 at
     n = 1e8, p = 0.1, k = 9970000) and gives `cdf(0) = 1` at
     n = 1e17, p = 1e-17.
  2. **The log pmf is a sum of large terms that cancel.** Above n = 170 the
     binomial coefficient comes from `ln_gamma`, and the three terms
     (each up to about 7e7 at n = 1e8) cancel to a value of size 1 to 30.
     On the grid the worst errors are about 2e-13 at n = 171, 1.5e-12 at
     n = 1000, 2.4e-11 at n = 1e4, 2.9e-9 at n = 1e6 and 3.1e-7 at n = 1e8
     (`pmf`), and up to 3.6e-8 (`ln_pmf`). Off the grid `pmf` fails from
     n = 180 (section "Confirmation checklist", step 4).

Every `pmf` point with n <= 170 passes, and so does every `ln_pmf` point
with n <= 170 except at k = 0 with p <= 1e-10. `sf` takes p directly and has
no failure from cause 1.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Binomial, Discrete, DiscreteCDF};

fn main() {
    let b = |n: u64, p: f64| Binomial::new(p, n).unwrap();
    println!("{:?}", b(10_000, 1e-20).ln_pmf(0)); // should be -1e-16
    println!("{:?}", b(1, 1e-10).ln_pmf(0)); // should be -1.00000000005e-10
    println!("{:?}", b(10_000, 0.5).pmf(5000)); // should be 0.007978646139382154
    println!("{:?}", b(100_000_000, 0.001).pmf(99_051)); // should be 1.378452558174878e-5
    println!("{:?}", b(100_000_000, 1e-10).cdf(0)); // should be 0.9900498337486731
    println!("{:?}", b(100_000_000_000_000_000, 1e-17).pmf(0)); // should be 0.3678794411714423
    println!("{:?}", b(100_000_000_000_000_000, 1e-17).cdf(0)); // should be 0.3678794411714423
}
```

This is the program that was run (release and debug mode give the same
output). It gives the "Crate" column below.

## Expected

| n | p | k | Method | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|---|
| 1e4 | 1e-20 | 0 | `ln_pmf` | 0.0 | -1e-16 | -1e-16 | 1 |
| 1 | 1e-10 | 0 | `ln_pmf` | -1.000000082790371e-10 | -1.00000000005e-10 | -1.00000000005e-10 | 8.3e-8 |
| 1e4 | 0.5 | 5000 | `pmf` | 0.007978646139266547 | 0.007978646139382154 | 0.007978646139382158 | 1.4e-11 |
| 1e8 | 0.001 | 99051 | `pmf` | 1.3784521253769605e-5 | 1.378452558174878e-5 | 1.378452558174896e-5 | 3.1e-7 |
| 1e8 | 1e-10 | 0 | `cdf` | 0.9900498327565194 | 0.9900498337486731 | 0.9900498337486731 | 1.0e-9 |
| 1e17 | 1e-17 | 0 | `pmf` | 1.0 | 0.3678794411714423 | 0.3678794411714422 | 1.7 |
| 1e17 | 1e-17 | 0 | `cdf` | 1.0 | 0.3678794411714423 | 0.36787944117144233 | 1.7 |

The last two rows are off the grid (n = 1e17 is not in it). The mpmath values
are the dataset's routes at 50 digits; at 100 digits they round to the same
doubles.

Second opinion: SciPy (`scipy.stats.binom.pmf`, `cdf`) agrees with mpmath
at every row above, and fails only 21 `pmf` and 4 `cdf` points of the
datasets. SciPy's `logpmf` is not a second opinion here: it fails 176
`binom_logpmf` points (up to 4.8e-8 at n = 1e8, also from a naive sum), so
for `ln_pmf` the second routes are mpmath ones, tested against the
dataset's route in `reference/tests/test_functions.py`: the product
C(n, k) p^k (1 - p)^(n - k) with an exact integer binomial coefficient and
1 - p formed exactly (11 points up to n = 1000), the difference of two tail
values from `mpmath.betainc` (A&S 26.5.24), and n log(1 - p) at k = 0 and
n log(p) at k = n. The first two rows follow by hand: n ln(1 - p) =
-n (p + p^2 / 2 + ...) is -1e-16 for n = 1e4, p = 1e-20 and
-1.00000000005e-10 for n = 1, p = 1e-10, and (1 - 1e-17)^(1e17) =
e^(-1 - 5e-18 - ...) rounds to 0.3678794411714423.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits to
   round to the same double; the routes (log-gamma terms with 100 extra bits
   and 1 - p taken exactly, and for the cdf the incomplete beta function with
   its complement taken from p) are tested against the finite sum, the
   product formula and `mpmath.betainc` in `reference/tests/test_functions.py`.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random points for `pmf` and `ln_pmf` (Python
   `random.Random(20261212)`): n = round(10^u) with u uniform in [0, 9]; p is
   10^v with v uniform in [-20, 0] for half of them, 1 - 10^w with w uniform
   in [-12, 0] for a quarter (both to 6 significant digits) and uniform in
   (0, 1) for the rest; k = floor(n p + z sqrt(n p (1 - p))) with z uniform
   in [-12, 12] for 80% of them (clamped to 0..n) and a uniform integer in
   0..n for the rest; reference by the dataset's routes at 50 and 100 digits
   (none unstable). `pmf` fails 1284, all from n = 180, worst per decade of
   n: 1.3e-12 (100 to 1000), 1.5e-11, 1.9e-10, 3.2e-9, 2.7e-8, 3.7e-7 and
   4.9e-6 (1e8 to 1e9). `ln_pmf` fails 1695, from n = 1, up to 100% at k = 0
   with tiny p (n = 44, p = 5.66e-18 returns 0). 2,000 random points for
   `cdf` (`random.Random(20261213)`, the same scheme with n up to 1e8; the
   rest of that scan is in finding 019): at 233 of them, from n = 23508,
   the true cdf at the rounded 1 - p (mpmath, 50 digits) is already out of
   tolerance, and statrs fails 230 of those 233 (worst 2.1e-7 at
   n = 84104724, p = 0.000606401, k = 50831). A scratch
   copy of `ln_pmf` (not committed) that uses `ln_1p(-p)` for ln(1 - p)
   passes 35 of the 213 failing `ln_pmf` grid points and 4 of the 197 `pmf`
   points (all of cause 1); adding an exact log binomial coefficient still
   leaves 56 and 74 failing, which shows that summing the large terms in
   doubles is itself the problem, not only `ln_gamma`'s rounding.
5. **Root cause** (from the source, `src/distribution/binomial/mod.rs` and
   `src/function/factorial.rs`): `ln_pmf` is
   `ln_binomial(n, x) + x * p.ln() + (n - x) * (1.0 - p).ln()` and `pmf` is
   its `exp()`, with `ln_binomial(n, k) = ln_factorial(n) - ln_factorial(k) -
   ln_factorial(n - k)` (a table up to 170, `ln_gamma(x + 1)` above).
   - **Cause 1:** `1.0 - p` is rounded before `ln`, so its relative error,
     up to 1.1e-16, becomes an absolute error of n times that in the log
     (and all of it when p < 1.1e-16, where `1.0 - p` is exactly 1).
     `ln_1p(-p)` avoids it. `Binomial::cdf` is
     `beta_reg(n - k, k + 1, 1.0 - p)`, the same rounded argument; the
     points listed here are those where the true function at the rounded
     argument is already out of tolerance (checked in mpmath at 50 digits),
     so no incomplete beta method could pass them. Boost and SciPy take the
     complement from p (`ibetac`), and statrs's own `sf` passes p directly.
   - **Cause 2:** near the most likely counts the three terms are each up to
     about n ln(n) (1.8e9 at n = 1e8) and cancel to about
     -ln(2 pi n p (1 - p)) / 2. Each term is rounded, so the sum carries an
     absolute error of a few units in the last place of the largest term,
     which becomes the relative error of `pmf`. Loader's saddle-point form
     (Stirling remainders plus the deviances k ln(k / (n p)) + n p - k and its
     mirror, formed without cancellation; R's `dbinom`, Boost's
     `ibeta_derivative` route) keeps every term small. This is the same
     cancellation as `Poisson::pmf` (finding 065).

## Bernoulli (added 2026-12-01)

`Bernoulli(p)` is a wrapper around `Binomial(p, 1)`: `pmf`, `ln_pmf` and
`sf` are the binomial ones at n = 1 (its `cdf` is its own, 1 - p rounded
once, which is right). At n = 1 cause 2 cannot happen (every term but one
is 0), so only cause 1 remains: `ln_pmf(0)` is ln of the rounded 1 - p.
`reference/data/bernoulli_logpmf.jsonl` (189 points, 27 p from 0 to 1 times
the counts 0, 1, 2, 3, 10, 1e6 and 1e18, tolerance 1e-13; the 137 points
where the pmf is 0 are tagged pole) fails at 10 points (list
`BERNOULLI_LOGPMF`), all at k = 0 with p from 1e-300 to 1e-5:

- p at most 2^-54 (5 points: 1e-300, 1e-100, 1e-20, 1e-17, 2^-54): 1 - p
  rounds to 1 and `ln_pmf(0)` is 0 instead of -p (100% error);
- the double after 2^-54 and p = 1e-16: 1 - p rounds to 1 - 2^-53, so the
  result is -1.11e-16 (100% and 11% off);
- p = 1e-15, 1e-10 and 1e-5: 8.0e-4, 8.3e-8 and 4.6e-12 off (about
  1.1e-16 / p).

p = 5e-324 passes only because its true value is subnormal (judged
relative to 2.2e-308, conventions). Every `pmf`, `cdf` and `sf` point
passes (worst 2.4e-14, `pmf(1)` and `sf(0)` at p = 1e-300, where
`exp(ln p)` and `beta_reg(1, 1, p)` lose |ln p| ulps), and so does every
`ln_pmf(1)`. Bernoulli's `inverse_cdf` is finding 066.

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Bernoulli, Discrete};

fn main() {
    let b = |p: f64| Bernoulli::new(p).unwrap();
    println!("{:?}", b(1e-20).ln_pmf(0)); // should be -1e-20
    println!("{:?}", b(1e-10).ln_pmf(0)); // should be -1.00000000005e-10
    println!("{:?}", b(1e-5).ln_pmf(0)); // should be -1.0000050000333337e-5
}
```

This is the program that was run (with finding 066's Bernoulli lines;
release and debug mode give the same output: 0.0,
-1.000000082790371e-10, -1.0000050000287824e-5).

| p | k | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|
| 1e-20 | 0 | 0.0 | -1e-20 | -1e-20 | 1 |
| 1e-10 | 0 | -1.000000082790371e-10 | -1.00000000005e-10 | -1.00000000005e-10 | 8.3e-8 |
| 1e-5 | 0 | -1.0000050000287824e-5 | -1.0000050000333337e-5 | -1.0000050000333337e-5 | 4.6e-12 |

Second opinion: SciPy (`scipy.stats.bernoulli.logpmf`) agrees with mpmath at every one of the 10 points; by hand,
ln(1 - p) = -p - p^2/2 - ... gives the same values.

### Checklist for the Bernoulli points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: the route is log of 1 - p formed exactly (mpmath
   `fsub` with `exact=True`) at 50 and 100 digits; it is tested in
   `reference/tests/test_functions.py` against the series -sum p^j / j
   (small p), against e ln 2 + ln m of the exact value split into 2^e m,
   and against the `binom_logpmf` route at n = 1.
3. **Second opinion**: see above.
4. **Off-grid**: 3,000 random points (`random.Random(20261226)`): p is
   10^v with v uniform in [-320, 0] for half (6 significant digits),
   1 - 10^w with w uniform in [-16, 0] for a quarter and uniform in (0, 1)
   for the rest; k in {0, 1, 2, 7, 1e18}, 0 and 1 twice as often; truth
   from exact fractions (logarithms by mpmath at 50 digits). `ln_pmf`
   fails 56, all at k = 0, largest p 8.06e-5, worst 100%; `pmf`, `cdf` and
   `sf` fail none.
5. **Root cause**: cause 1 above (`(1.0 - p).ln()` in
   `src/distribution/binomial/mod.rs`); `ln_1p(-p)` avoids it.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 57 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Binomial` | `cdf + sf = 1` | 5 | `PROPERTIES_BINOMIAL` |
| `Binomial` | `inverse_cdf(cdf(x))` round trip | 4 | `PROPERTIES_BINOMIAL` |
| `Binomial` | the cdf equals the running sum of the pmf | 34 | `PROPERTIES_BINOMIAL` |
| `Binomial` | the pmf sums to 1 | 14 | `PROPERTIES_BINOMIAL` |

## Fix

Milestone 7, part 75 (2026-12-13): patch 0003 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch))
fixes `beta_reg` (finding 019). With it, 1 of the 7 `BINOM_CDF_ROUNDED`
points passes. Of the other 6, 5 still fail only through the rounded
1 - p (fix crate list `BINOM_CDF_ROUNDED`), and 1, at n = 1e8, also needs
the large-shape method and is listed under finding 019 there. `pmf` and
`ln_pmf` are untouched (part 79).

Milestone 7, part 76 (2026-12-13): patch 0004 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch))
makes the callers give `beta_reg` x and 1 - x separately (a crate-private
`beta_reg_xy` returns both tails, each computed directly where it is the
smaller) and adds Temme's uniform expansion (BASYM; Temme, Special
Functions (1996), 11.3.3; DLMF 8.18(ii); DiDonato and Morris, ACM TOMS 18
(1992) 360-373) for both shapes above 3000 near the mean.
`Binomial` passes p and 1 - p, so the 5 remaining `BINOM_CDF_ROUNDED`
points are cleared, and the n = 1e8 point listed under finding 019 passes
too. `cdf` and `sf` are now within 2.7e-13 everywhere on `binom_cdf` and
`binom_sf`. `pmf` and `ln_pmf` are untouched (part 79).

Milestone 7, part 79 (2026-12-13): the combined patch (one patch in place
of the series 0001 to 0006, which stays in git history at `07120f4`) adds
`pmf` and `ln_pmf` in Loader's saddle-point form (C. Loader, "Fast and
Accurate Computation of Binomial Probabilities", 2000): ln pmf =
ln(n / (2 pi k (n - k))) / 2 + delta(n) - delta(k) - delta(n - k) -
D(k, n p) - D(n - k, n (1 - p)), with delta the remainder of Stirling's
formula (an mpmath table to 15, then DLMF 5.11.1) and D(x, m) =
x ln(x / m) + m - x (the series of DLMF 4.6.4 where x and m are close).
Every term is of the size of the result, so cause 2 is gone; n p is formed
exactly as two doubles, so n p - k and n (1 - p) never round 1 - p, and
k = 0 takes n ln_1p(-p), so cause 1 is gone. The sums are carried in two
doubles (Knuth's two-sum) so that a log pmf near -700 does not cost its
ulp (1.1e-13 of the pmf). `Bernoulli`'s `pmf` and `ln_pmf` are
`Binomial(p, 1)`'s and are fixed with it. Written from the paper and the
DLMF; not from R's `dbinom` (GPL).

Verified as `statrs_fix::distribution::Binomial` and `Bernoulli`
([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)):

| Dataset | statrs 0.19.1: failing points | with the combined patch: failing, worst |
|---|---|---|
| `binom_pmf` (1222) | 197 | 0, 5.3e-14 |
| `binom_logpmf` (1222) | 213 | 0, 2.3e-16 |
| `bernoulli_pmf` (189) | 0 | 0, 2.4e-14 |
| `bernoulli_logpmf` (189) | 10 | 0, 1.4e-16 |

All 420 grid points of this finding's `pmf` and `ln_pmf` lists are
cleared. Off the grid (random scheme of step 4 below, run against a
50-digit mpmath route): 33,000 points with n up to 1e12 (seeds 79001 and
79002), worst 7.3e-14 (`pmf`) and 3.1e-16 (`ln_pmf`); 150,000 points in
the far tail with ln pmf from -745 to -1 (seeds 79003 to 79005), none
above 2e-13 (worst 1.9e-13, within 1.1 ulps of the log pmf), where SciPy
fails 10,339 of 20,000 (worst 6e-9). The test
`binomial_pmf_branches_and_far_tail` in `crates/check-statrs-fix` covers
each branch and the far tail; CI keeps the worst errors below 6e-14
(`binom_pmf`) and 3e-16 (`binom_logpmf`). The 57 property points of this
finding are rerun in `docs/status.md`, part 79.

## Notes

`pmf` and `ln_pmf` are the binomial likelihood, so a fit or test summed over
many counts inherits their error. Cause 1 matters for rare events in large
populations (p below about 1e-10 with n p not small): the probability of no
event comes back as 1. `sf` does not have cause 1, but both `cdf` and `sf`
also have the incomplete beta function's errors (finding 019), and
`inverse_cdf` inherits the cdf's (finding 066).
