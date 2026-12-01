# 066: statrs Poisson and Binomial inverse_cdf are off in both tails (Binomial also panics)

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Poisson` and,
  since 2026-12-01, `statrs::distribution::Binomial`, method `inverse_cdf`:
  the default `DiscreteCDF::inverse_cdf`, which neither overrides)
- **Severity:** high (silently wrong answers: a quantile off by 1 to 65
  counts; for Binomial with 1e8 trials also a panic near the median)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** 8 of the 540 points of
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
0, the minimum) and every p from 1e-300 to 1 - 1e-10, except the 20 at
p = 1, where the quantile is +inf: those are finding 069
([069-statrs-discrete-inverse-cdf-at-one.md](069-statrs-discrete-inverse-cdf-at-one.md)).

`Binomial::inverse_cdf` (added 2026-12-01, part 43) is the same default
search and has the same two tail problems, plus a worse one: at n = 1e8 it
**panics** near the median, because the cdf it searches is not monotone
there (finding 019). 38 of the 1713 points of `binom_ppf.jsonl` fail (list
`BINOM_PPF`); section "Binomial" below.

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
points too (it fails 29 of the 520 points with p < 1: 20 at p = 0, where it returns -1,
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

## Binomial (added 2026-12-01)

statrs's `Binomial` does not override `inverse_cdf` either, so it uses the
default search above over `Binomial::cdf`, which is
`beta_reg(n - k, k + 1, 1.0 - p)` (findings 019 and 067). In this section
q is the probability level and p the success probability. 38 of the 1713
points of `reference/data/binom_ppf.jsonl` fail (tolerance 0), in four
groups:

1. **Upper tail** (8 points, q = 1 - 1e-15, n from 5 to 1e8): off by 1 to
   27, as for Poisson: 4 instead of 5 at n = 5, p = 0.001.
2. **Lower tail, tiny q** (10 points, q = 5e-324, n from 1e4 to 1e8): off by
   1 to 47 in either direction (71 instead of 72 at n = 1e6, p = 0.001). The
   true tail values next to these quantiles are subnormal or smaller, and
   statrs's cdf loses them or rounds them (findings 019 and 067).
3. **Panics** (13 points, n = 1e8, p = 0.1, 0.5 and 0.9, q from 0.25 to
   0.75): "called `Option::unwrap()` on a `None` value". No answer at all
   for the median of a binomial with 1e8 trials.
4. **Middle, wrong count** (7 points, n = 1e6 and 1e8): off by 1 to 8
   (500001 instead of 500000 at n = 1e6, p = 0.5, q = 0.5; 90000768 instead
   of 90000760 at n = 1e8, p = 0.9, q = 0.6), where the cdf is off by
   2.4e-3 and more (finding 019).

Every other point passes, among them all at q = 0, at q = 1 (where statrs
returns n, which is right for every p > 0; for p = 0 statrs returns 0 for
every q, also right) and every q from 1e-300 to 1 - 1e-10 for n up to 1e4.

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Binomial, DiscreteCDF};

fn main() {
    let b = |n: u64, p: f64| Binomial::new(p, n).unwrap();
    println!("{:?}", b(5, 0.001).inverse_cdf(0.999999999999999)); // should be 5
    println!("{:?}", b(5, 0.001).cdf(4)); // 0.999999999999999 = q, true value 1 - 1.0e-15
    println!("{:?}", b(1_000_000, 0.5).inverse_cdf(0.5)); // should be 500000
    println!("{:?}", b(1_000_000, 0.001).inverse_cdf(5e-324)); // should be 72
    println!("{:?}", b(100_000_000, 0.9).inverse_cdf(0.6)); // should be 90000760
    println!("{:?}", b(100_000_000, 0.5).inverse_cdf(0.5)); // should be 50000000; panics
}
```

This is the program that was run (release and debug mode give the same
output: 4, 0.999999999999999, 500001, 71, 90000768, then the panic).

| n | p | q | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|---|
| 5 | 0.001 | 1 - 1e-15 | 4 | 5 | 4 |
| 1e6 | 0.5 | 0.5 | 500001 | 500000 | 500000 |
| 1e6 | 0.001 | 5e-324 | 71 | 72 | 71 |
| 1e8 | 0.9 | 0.6 | 90000768 | 90000760 | 90000760 |
| 1e8 | 0.5 | 0.5 | panic | 50000000 | 50000000 |
| 1e8 | 0.5 | 1 - 1e-15 | 50039680 | 50039707 | 50039742 |
| 1e8 | 0.5 | 5e-324 | 49807616 | 49807663 | 49807697 |

Second opinion: SciPy (`scipy.stats.binom.ppf`) agrees with mpmath in the
middle but is wrong in both tails too (it fails 95 of the 1713 points), so
the second route is mpmath's: `reference/tests/test_functions.py` checks at
9 quantiles (among them n = 5 at q = 0.99, n = 1e6 at q = 0.5 and 5e-324,
n = 1e8 at q = 0.25 and 1 - 1e-15) that the tail values on both sides of
the generator's answer, taken from the cdf and sf routes (incomplete beta,
A&S 26.5.24), enclose q (or 1 - q in the upper half). At n = 5, p = 0.001
by hand: S(4) = p^5 = 1e-15 is above 1 - q = 9.99e-16 and S(5) = 0, so the
quantile is 5.

### Checklist for the Binomial points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: the generator walks pmf terms from a count found by
   a normal approximation with the Cornish-Fisher term (A&S 26.2.23) and
   requires mpmath at 50 and 100 digits to agree; it refuses any q
   within 1e-9 (relative) of a step of the cdf (15 grid points left out);
   the bracket test above ties it to the cdf and sf routes.
3. **Second opinion**: see above.
4. **Off-grid**: 1,500 random points (Python `random.Random(20261214)`):
   n = round(10^u) with u uniform in [0, 8]; p as in finding 067's scan;
   q uniform in (0, 1) for half of them, 10^v with v uniform in [-300, 0]
   for a quarter and 1 - 10^w with w uniform in [-16, 0] for the rest (both
   to 6 significant digits); none within the 1e-9 margin. 33 fail, from
   n = 154 (2 between 100 and 1000, 1, 4, 5, 6 and 15 between 1e7 and 1e8),
   2 of them panics (n = 23332480, p = 0.394, q = 0.596 and n = 5845091,
   p = 0.750, q = 0.517). The others are off by 1 to 235: n = 28967196,
   p = 0.297, q = 0.491 gives 8610852 instead of 8610617, and
   n = 31156, p = 2.38e-17, q = 1 - 3.2e-13 gives 0 instead of 1 (there the
   cdf's rounded 1 - p makes cdf(0) = 1, finding 067).
5. **Root cause**: the default search compares only the cdf with q.
   - **Upper tail:** as for Poisson; at n = 5, p = 0.001 the cdf(4) =
     1 - 1e-15 rounds to q itself, so the search stops at 4. Comparing
     `sf` (accurate in the upper tail apart from finding 019) with 1 - q
     would find 5.
   - **Lower tail, q = 5e-324:** the cdf values next to the quantile are
     below the smallest normal double, where statrs's cdf flushes or rounds
     them. Here even a correctly rounded double cdf would miss (it gives
     71 instead of 72 at n = 1e6, p = 0.001, and misses at all 10 points);
     only a comparison in a wider range, for example of logarithms, gets
     them right (the dataset's tolerance reason says so).
   - **Panics and wrong middle counts:** `integral_bisection_search`
     returns `None` when the cdf at the midpoint is not between its values
     at the ends ("f found not monotone on interval") or q is not between
     the cdf at the two starting bounds, and `inverse_cdf` unwraps it. With
     n = 1e8 the cdf near the mean comes from a continued fraction cut off
     after 140 steps (finding 019) and takes values such as -0.54 and 0.18,
     so the search meets a decreasing step and panics; at n = 1e6 the cdf is
     off by 2.4e-3 at the mean, enough to move the answer by 1.

## Notes

statrs documents the default discrete `inverse_cdf` as possibly
"ill-behaved" because of rounding and recommends specialized versions, but
`Poisson` has none, so callers get the default. The lower-tail cases need
p below 1e-308, so they matter mainly to code that maps very small
probabilities (for example from log-space computations) to counts; the
upper-tail ones need p within about 1e-13 of 1, which a caller asking for an
extreme upper quantile (for example a "1 in 10^15" level) does meet.
p = 1 returns `u64::MAX`, the documented maximum (0 for lambda below about
5.55e-17). The dataset first left that point out; since 2026-12-01 the
owner's rule is that a finite quantile where the true answer is +inf is
crate wrong, so the 20 points at p = 1 are in the dataset and are finding
069.
