# 066: statrs Poisson inverse_cdf is off in both tails

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Poisson`, method
  `inverse_cdf`: the default `DiscreteCDF::inverse_cdf`, which `Poisson` does
  not override)
- **Severity:** high (silently wrong answers: a quantile off by 1 to 65 counts)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** 8 of the 520 points of
  `reference/data/poisson_ppf.jsonl` (tolerance 0: the quantile is a whole
  number). The exact list is `POISSON_PPF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Two groups, by
  cause (section "Root cause"):
  1. **Upper tail** (3 points, p = 1 - 1e-15 at lambda = 500, 1e5 and 1e8):
     off by 1, 2 and 65. Off the grid this happens from lambda = 3 for p
     within about 1e-13 of 1, off by up to 19 in the scan.
  2. **Lower tail, tiny p** (5 points, p = 5e-324 at lambda = 1e3, 1e4,
     1e5, 1e6 and 1e8): too large by 11 to 5,702 (82 instead of 71 at
     lambda = 1000). Off the grid this happens for p below about 1e-308 from
     lambda = 917.

Every other point passes, including the 20 at p = 0 (where statrs returns
0, the minimum) and every p from 1e-300 to 1 - 1e-10.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{DiscreteCDF, Poisson};

fn main() {
    let p = |l: f64| Poisson::new(l).unwrap();
    println!("{:?}", p(1000.0).inverse_cdf(5e-324)); // should be 71
    println!("{:?}", p(500.0).inverse_cdf(0.999999999999999)); // should be 688
    println!("{:?}", p(1000.0).cdf(71)); // 0.0, true value 6.42e-324
    println!("{:?}", p(500.0).cdf(687)); // 0.999999999999999 = p, true value 1 - 1.041e-15
}
```

This is the program that was run (release and debug mode give the same
output; it also printed the lines of findings 012 and 065).

## Expected

| lambda | p | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|
| 1000 | 5e-324 | 82 | 71 | 72 |
| 1e4 | 5e-324 | 6469 | 6409 | 6409 |
| 1e8 | 5e-324 | 99621274 | 99615572 | 99616840 |
| 500 | 1 - 1e-15 | 687 | 688 | 687 |
| 1e5 | 1 - 1e-15 | 102520 | 102522 | 102521 |
| 1e8 | 1 - 1e-15 | 100079360 | 100079425 | 100079424 |

(1 - 1e-15 is the double 0.999999999999999, so 1 - p = 9.99e-16.)

Second opinion: SciPy (`scipy.stats.poisson.ppf`) is wrong at most of these
points too (it fails 29 of the 520 points: 20 at p = 0, where it returns -1,
and 9 in the far tails), so the second route is mpmath's: the generator
finds the quantile by adding pmf terms from a count on the far side, and
`reference/tests/test_functions.py` checks at every row above that the tail
probabilities on both sides of the quantile, taken directly from the cdf and
sf routes, enclose p (or 1 - p in the upper half). For lambda = 1000 at
p = 5e-324 and lambda = 500 at 1 - 1e-15 the finite sum
F(k) = e^-lambda sum_(j <= k) lambda^j / j! (DLMF 8.4.10) gives the same
brackets: F(70) = 4.6e-325 < 5e-324 <= F(71) = 6.4e-324, and
S(687) = 1.04e-15 > 1 - p = 9.99e-16 >= S(688) = 7.5e-16 (checked in mpmath at 50
digits while preparing this finding; the dataset's routes are tested
against that sum at other points).

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits to
   agree, and refuses any p within 1e-9 (relative) of a step of the cdf; the
   bracket is tested against the cdf and sf routes, which are tested against
   the finite sum DLMF 8.4.10 (`reference/tests/test_functions.py`).
3. **Second opinion**: see "Expected".
4. **Off-grid**: 1,500 random points (Python `random.Random(20261211)`):
   lambda = 10^u with u uniform in [-3, 7]; a third with p = 10^v (v
   uniform in [-323.3, -1]), a third with p = 1 - 10^v (v uniform in
   [-15.9, -1]), a third with p uniform in (0, 1); reference by the
   dataset's route at 50 digits; none within the 1e-9 margin. 28 fail:
   - 23 with p within 7.3e-14 of 1, from lambda = 3, off by up to 19 in either
     direction (lambda = 343065.2, p = 1 - 1.1e-16: 347904 instead of
     347885). A copy of the search (scratch, not committed) that compares
     the sf with 1 - p in the upper half instead of the cdf with p gives
     the true quantile at all 23.
   - 5 with p from 2e-323 to 2e-313, from lambda = 917, too large by 4 to 59
     (lambda = 22470.1, p = 7.1e-320: 17049 instead of 16990). At each of
     them the true F(k) is below 2.2e-308, the range where statrs's cdf
     returns 0.
   The other 1,472 pass, among them every p from 1e-300 up to 1 - 1e-13.
5. **Root cause** (from the source, `src/distribution/mod.rs`, the default
   `DiscreteCDF::inverse_cdf`): it returns the minimum when
   p <= cdf(min), doubles an upper bound from 2 while cdf(ub) < p, and then
   bisects (`internal::integral_bisection_search`) for the smallest k with
   cdf(k) >= p, using only the cdf.
   - **Upper tail:** near 1 the cdf (`gamma_ur(k + 1, lambda)`) has an
     absolute error of about 1e-16, as large as 1 - p itself. At
     lambda = 500 the true F(687) = 1 - 1.04e-15 rounds to p =
     0.999999999999999 exactly, so the search stops at 687. Comparing the
     sf (`gamma_lr`, accurate to its own size there) with 1 - p, which is
     exact for a double p > 1/2, would find 688; statrs's own continuous
     default inverse already switches to the sf above 1/2.
   - **Lower tail:** `Poisson::cdf` is `gamma_ur(k + 1, lambda)`, which
     returns 0 for results below about 1e-311 here (finding 012, cause 2:
     F(81) = 9.5e-313 at lambda = 1000 comes back as 0, F(82) = 1.16e-311
     does not). So every k with a tiny true F(k) looks like cdf(k) = 0 < p,
     and the search returns the first k whose cdf is not flushed: 82 at
     lambda = 1000. At lambda = 1e8 the cdf's large-shape error (finding
     012, cause 1) adds to this.

## Notes

statrs documents the default discrete `inverse_cdf` as possibly
"ill-behaved" because of rounding and recommends specialized versions, but
`Poisson` has none, so callers get the default. The lower-tail cases need
p below 1e-308, so they matter mainly to code that maps very small
probabilities (for example from log-space computations) to counts; the
upper-tail ones need p within about 1e-13 of 1, which a caller asking for an
extreme upper quantile (for example a "1 in 10^15" level) does meet.
p = 1 returns `u64::MAX`, the documented maximum; the dataset leaves that
point out (its grid description says why).
