# 070: statrs NegativeBinomial pmf and ln_pmf lose digits (up to giving values above 1), are NaN at p = 1, and sf rounds 1 - p

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::NegativeBinomial`,
  methods `pmf` and `ln_pmf` of `Discrete`, and `sf` of `DiscreteCDF`)
- **Severity:** high (silently wrong answers: `pmf` returns 9.9e29 where the
  true value is 4.0e-14, NaN where it is 1, and is 1.3e-12 off at r = 1000,
  p = 0.5; `sf` returns exactly 1 where the true value is 4.5e-5)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 381 of the 1772 points of
  `reference/data/nbinom_pmf.jsonl` (tolerance 2e-13), 422 of the 1632
  points of `reference/data/nbinom_logpmf.jsonl` that are not tagged pole
  (tolerance 1e-13) and 89 of the 1772 points of
  `reference/data/nbinom_sf.jsonl` (tolerance 1e-12). The exact lists are
  `NBINOM_PMF`, `NBINOM_LOGPMF` and `NBINOM_SF_ROUNDED` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Three causes
  (section "Confirmation checklist", step 5):
  1. **`ln_pmf` is a sum of large log-gamma terms that cancel** (371 `pmf`
     and 412 `ln_pmf` points, every r on the grid and every p < 1). The
     answer is a small difference of rounded numbers as large as 4e19, so
     the error grows with r and k: 1.3e-12 at r = 1000, p = 0.5, k = 955,
     2.3e-11 at r = 0.5, p = 0.001, k = 1e4, and for k above about 1e15 the
     result has no correct digits. `pmf` then returns values above 1 or inf
     at 14 grid points: 9.9e29 at r = 1e6, p = 1e-10,
     k = 9,999,999,999,000,000 (true value 4.0e-14), inf at r = 1e8,
     p = 1e-10, k = 9.997e17, and 0.001 at r = 0.01, p = 1e-300, k = 1e18
     (true value 1.5e-23, because r + k and k + 1 both round to 1e18). 14 of
     the `ln_pmf` points are at k = 0 with p of 0.9 or more, where the
     log pmf is small and the whole error is statrs's `ln_gamma(1) = -4.4e-16`
     (finding [030](030-statrs-ln-gamma.md)): 8.9e-13 relative at r = 0.5,
     p = 0.999 and 4.4e-4 at r = 0.01, p = 1 - 1e-10, where the true value is
     -1.0e-12.
  2. **NaN at p = 1, k = 0** (10 `pmf` and 10 `ln_pmf` points, one per r):
     all the mass is at 0, so the pmf is 1 and the log pmf 0, but
     `k * ln_1p(-p)` is 0 times -inf.
  3. **`sf` evaluates at a rounded 1 - p** (89 `sf` points, p = 1e-300,
     1e-17 and 1e-10). Below 1.1e-16, 1 - p rounds to exactly 1 and `sf`
     returns exactly 1: at r = 1, p = 1e-17, k = 1e18 the true value is
     (1 - p)^(k + 1) = 4.5e-5, and at p = 1e-300 every point returns 1 (0.1%
     off for r = 0.01). At p = 1e-10 the rounding alone moves the answer by
     up to 5.9e-9 relative (r = 0.01, k = 1e4).

The other `sf` failures (213 points) and all 258 `cdf` failures are in
statrs's `beta_reg`, which both call: finding
[019](019-statrs-beta-cdf.md), section "NegativeBinomial cdf and sf".
`inverse_cdf` is the default discrete search: findings
[066](066-statrs-poisson-inverse-cdf.md) and
[069](069-statrs-discrete-inverse-cdf-at-one.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, DiscreteCDF, NegativeBinomial};

fn main() {
    let nb = |r: f64, p: f64| NegativeBinomial::new(r, p).unwrap();
    println!("{:?}", nb(1000.0, 0.5).pmf(955)); // should be 0.005499677506461733
    println!("{:?}", nb(0.5, 0.001).pmf(10_000)); // should be 8.059384853556254e-9
    println!("{:?}", nb(1e6, 1e-10).pmf(9_999_999_999_000_000)); // should be 3.9894224717619114e-14
    println!("{:?}", nb(0.01, 1e-300).pmf(1_000_000_000_000_000_000)); // should be 1.5221984288374876e-23
    println!("{:?}", nb(2.5, 1.0).pmf(0)); // should be 1.0
    println!("{:?}", nb(2.5, 1.0).ln_pmf(0)); // should be 0.0
    println!("{:?}", nb(0.5, 0.999).ln_pmf(0)); // should be -0.0005002501667917672
    println!("{:?}", nb(1.0, 1e-17).sf(1_000_000_000_000_000_000)); // should be 4.5399929762484814e-5
    println!("{:?}", nb(0.01, 1e-10).sf(10_000)); // should be 0.12406579782850617
}
```

This is the program that was run (release and debug mode give the same
output, the "Crate" column below).

## Expected

| r | p | k | Method | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|---|
| 1000 | 0.5 | 955 | `pmf` | 0.005499677506469071 | 0.005499677506461733 | 0.005499677506461722 | 1.3e-12 |
| 0.5 | 0.001 | 1e4 | `pmf` | 8.059384853744409e-9 | 8.059384853556254e-9 | 8.05938485355626e-9 | 2.3e-11 |
| 1e6 | 1e-10 | 9999999999000000 | `pmf` | 9.925843841939823e29 | 3.9894224717619114e-14 | 3.9894224717619146e-14 | 2.5e43 |
| 0.01 | 1e-300 | 1e18 | `pmf` | 0.0010000000000000002 | 1.5221984288374876e-23 | 1.522196523799456e-23 | 6.6e19 |
| 2.5 | 1 | 0 | `pmf` | NaN | 1.0 | 1.0 | |
| 2.5 | 1 | 0 | `ln_pmf` | NaN | 0.0 | 0.0 | |
| 0.5 | 0.999 | 0 | `ln_pmf` | -0.0005002501667913231 | -0.0005002501667917672 | -0.0005002501667917672 | 8.9e-13 |
| 1 | 1e-17 | 1e18 | `sf` | 1.0 | 4.5399929762484814e-5 | 4.5399929762484854e-5 | 2.2e4 |
| 0.01 | 1e-10 | 1e4 | `sf` | 0.12406579709065713 | 0.12406579782850617 | 0.12406579782850621 | 5.9e-9 |

The mpmath values are the dataset's routes at 50 digits; at 100 digits they
round to the same doubles (no `nbinom_*` point is unstable).

Second opinion: SciPy (`scipy.stats.nbinom`) agrees with mpmath at every row
but the fourth, where it is 1.3e-6 off (its own large-k error). It fails 59
`nbinom_pmf` points and 399 `nbinom_logpmf` points itself (its `logpmf` uses
the same sum of log-gamma terms), so for `ln_pmf` the second routes are
mpmath ones, tested against the dataset's route in
`reference/tests/test_functions.py`: for whole r the product formula
C(r + k - 1, k) p^r (1 - p)^k with an exact binomial coefficient and 1 - p
exact; for fractional r the product of (r + j) / (j + 1) for j < k, times
p^r (1 - p)^k; for r = 1 the geometric form log p + k log1p(-p), at every
r = 1 grid point up to k = 1e18. By hand: at p = 1 the pmf is p^r = 1 at
k = 0; at r = 1, p = 1e-17, k = 1e18 the sf is
exp((k + 1) log1p(-p)), about e^-10 = 4.54e-5; and at
r = 0.5, p = 0.999, k = 0 the log pmf is r log p = 0.5 log(0.999) =
-0.0005002501667917672.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits
   to round to the same double. The log pmf route adds 100 + log2(1 / p)
   extra bits for the cancelling log-gamma terms, and takes log(1 - p) as
   `log1p(-p)` from the exact p; the tail routes are the beta cdf and sf
   routes at x = p with 1 - p exact. They are tested against the product
   formulas, the geometric closed forms at r = 1, and the finite pmf sum for
   whole and fractional r (`reference/tests/test_functions.py`).
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random points (Python `random.Random(20261218)`):
   r = 10^u with u uniform in [-2, 8], p = 10^v with v uniform in [-20, 0]
   for half of them, 1 - 10^w with w uniform in [-12, -0.3] for a quarter
   and uniform in (0, 1) for the rest (all to 6 significant digits, which
   makes 390 of the p exactly 1); k = floor(mean + z sd) with z uniform in
   [-10, 10] for 70% of them and floor(10^t) with t uniform in [0, 18] for
   the rest; references by the dataset's routes at 50 digits.
   - At p = 1: `pmf` and `ln_pmf` are NaN at all 271 points with k = 0
     (cause 2) and right at the others.
   - At p < 1 (2,610 points): `pmf` fails 1,198 and `ln_pmf` 1,564, from
     r = 0.0101. Evaluating statrs's formula with each log-gamma and log
     term correctly rounded and then summed in doubles reproduces 1,164 of
     the `pmf` failures and 1,443 of the `ln_pmf` failures; the other 34
     and 121 also need statrs's `ln_gamma` errors (finding 030). With
     r <= 100, p >= 0.001 and k <= 1e4 there are still 28 `pmf` failures
     (worst 1.3e-11) and 82 `ln_pmf` failures (worst 2.6e-8, at k = 0 and p
     next to 1).
   - `sf` fails 941 points, 133 of them because mpmath itself, evaluated at
     statrs's rounded 1 - p, is wrong by more than statrs's distance from it
     (cause 3; up to a factor 8e4 off); the others are finding 019.
5. **Root cause** (from the source, `src/distribution/negative_binomial.rs`):
   - **Cause 1:** `ln_pmf` is
     `ln_gamma(r + k) - ln_gamma(r) - ln_gamma(k + 1.0) + r * p.ln() + k * (-p).ln_1p()`
     and `pmf` is `ln_pmf(x).exp()`. Each log-gamma term is rounded to a
     double (and r + k and k + 1 are rounded before it, above 2^53), and the
     sum cancels to the size of the result, so its absolute error is about
     the largest term times 2^-53 (4e19 times 1.1e-16 = 4400 at k = 1e18).
     `pmf` turns an absolute error in the log into the same relative error,
     and into values above 1 when the error is positive and large. Boost
     computes the pmf as p / (r + k) times `ibeta_derivative(r, k + 1, p)`,
     which combines the gamma terms in a Lanczos ratio before rounding.
     At k = 0 the first two terms are equal and cancel exactly, and the
     third is `ln_gamma(1)`, which statrs returns as -4.4e-16 instead of 0
     (finding 030); next to p = 1 that is the whole error.
   - **Cause 2:** at p = 1 and k = 0, `k * (-p).ln_1p()` is 0 * -inf = NaN.
     statrs's own unit tests assert NaN there (`test_is_nan(1.0, 1.0,
     pmf(0))`), so this is known and kept, but the distribution at p = 1
     is well defined (a point mass at 0).
   - **Cause 3:** `sf` is `beta_reg(k + 1.0, r, 1. - p)`. The rounding of
     1 - p (up to 1.1e-16 relative to 1, so up to 100% relative to p) moves
     I_(1-p)(k + 1, r) by about (k + 1) times that rounding, and when
     1 - p rounds to 1 `beta_reg` returns exactly 1. `cdf` passes p itself
     (`beta_reg(r, k + 1.0, p)`) and has no such step.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 168 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `NegativeBinomial` | `cdf + sf = 1` | 41 | `PROPERTIES_NEGATIVE_BINOMIAL` |
| `NegativeBinomial` | the cdf equals the running sum of the pmf | 107 | `PROPERTIES_NEGATIVE_BINOMIAL` |
| `NegativeBinomial` | the pmf sums to 1 | 20 | `PROPERTIES_NEGATIVE_BINOMIAL` |

## Fix

Milestone 7, part 75 (2026-12-13): patch 0003 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch))
fixes `beta_reg` (finding 019), which shows how much of `sf` is this
finding's: in `crates/statrs-fix` all 89 `NBINOM_SF_ROUNDED` points still
fail, and so do 52 points that statrs lists under `NBINOM_SF` (finding 019),
because with `beta_reg` fixed only the rounded 1 - p is left; the fix
crate's list `NBINOM_SF_ROUNDED` has these 141. Part 76 is planned to take
the complement from p.

Milestone 7, part 76 (2026-12-13): patch 0004 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch))
makes the callers give `beta_reg` x and 1 - x separately (a crate-private
`beta_reg_xy` returns both tails, each computed directly where it is the
smaller) and adds Temme's uniform expansion (BASYM; Temme, Special
Functions (1996), 11.3.3; DLMF 8.18(ii); DiDonato and Morris, ACM TOMS 18
(1992) 360-373) for both shapes above 3000 near the mean.
`NegativeBinomial` passes p and 1 - p (cause 3), so all 141 points of the
fix crate's `NBINOM_SF_ROUNDED` are cleared, and it moves the pair from
the f64 nearest k + 1 to the exact k + 1 (DLMF 8.17.21). `cdf` and `sf` are
within 2.3e-13 on `nbinom_cdf` and `nbinom_sf`. Causes 1 and 2 (`pmf` and
`ln_pmf`) were left (part 79).

Part 127 (2026-12-26), part 13 of the same patch, fixes causes 1 and 2. The probability of k > 0 failures is written from the deviances of r and k from their means in Loader's form (Loader (2000)), with 1 - p and r + k in two doubles, and Stirling remainders in place of the log-gammas; k = 0 is p^r, which is 1 at p = 1. No signature changes.

- **On the data:** all 381 `pmf` and 422 `ln_pmf` points pass, worst 4.8e-14 and 5.2e-16. The property checks pass too.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it): none of 32,000 `pmf` and as many `ln_pmf` values is beyond the limits, worst 9.3e-14 and 1.7e-15; the release misses them at 7,376 and 17,423.
- **Speed:** `pmf` 129 to 241 ns instead of 72, `ln_pmf` 139 to 238 instead of 63.
- **Not changed:** `cdf` and `inverse_cdf` panic for r = 0, which `new` accepts (the release does too; no dataset holds it). `try_inverse_cdf` gives 0 there.

## Notes

The negative binomial is the usual model for overdispersed counts (RNA-seq
reads, insurance claims, ecology); `pmf` and `ln_pmf` are what a likelihood
or a fit calls, so cause 1 matters in exactly the common use. The error is
small for small r and k (at most 2.9e-13 on the grid for r <= 10, k <= 100
and 0.1 <= p < 1, k > 0) and grows with both: about 1e-12 at r = 1000, 1e-11 at k = 1e4, and no
correct digits once k is near 1e15. A log-likelihood summed over many counts
adds these errors up. Cause 2 needs p = 1 exactly, a degenerate but valid
parameter. Cause 3 matters when p is below about 1e-8, a rare-success
model; the sf is then wrong in the digits that a p-value reads.
