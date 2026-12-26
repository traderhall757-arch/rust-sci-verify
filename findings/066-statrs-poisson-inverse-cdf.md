# 066: statrs Poisson, Binomial, NegativeBinomial, Hypergeometric, DiscreteUniform and Bernoulli inverse_cdf are off in both tails (Binomial, NegativeBinomial and DiscreteUniform also panic)

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Poisson` and,
  since 2026-12-01, `statrs::distribution::Binomial`,
  `statrs::distribution::NegativeBinomial`,
  `statrs::distribution::Hypergeometric`,
  `statrs::distribution::DiscreteUniform` and
  `statrs::distribution::Bernoulli`, method `inverse_cdf`: the
  default `DiscreteCDF::inverse_cdf`, which none of them overrides)
- **Severity:** high (silently wrong answers: a quantile off by 1 to 65
  counts, 2,001 for NegativeBinomial; for Binomial with 1e8 trials and
  NegativeBinomial with p = 1e-10 also a panic; for DiscreteUniform with
  quantiles beyond +-2^62 a panic in a debug build and an endless loop in
  a release build)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Partly fixed in
  `crates/statrs-fix` by
  patch 0005 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch))
  (Milestone 7, part 77, 2026-12-13; section "Fix": 19 points at q = 5e-324
  remain). Not submitted: nothing goes upstream without the owner's approval.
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

`NegativeBinomial::inverse_cdf` (added 2026-12-01, part 45) is the same
default search and has the same three kinds of failure: 28 of the 1124
points of `nbinom_ppf.jsonl` below q = 1 fail (list `NBINOM_PPF`),
4 of them panics at p = 1e-10; section "NegativeBinomial" below.

`Hypergeometric::inverse_cdf` (added 2026-12-01, part 46) is the same
default search: 2 of its 667 points fail through the search itself (list
`HYPERGEOM_PPF_SEARCH`), both in the upper tail; section "Hypergeometric"
below. Its other 59 failures are statrs's cdf (finding
[052](052-statrs-hypergeometric.md)).

`DiscreteUniform::inverse_cdf` (added 2026-12-01, part 47) is the same
default search on `i64` counts: 37 of its 323 points fail through the
search itself (list `RANDINT_PPF_SEARCH`), 36 of them overflows of the
search's own integer arithmetic; section "DiscreteUniform" below. Its
other 4 failures are statrs's cdf (finding
[072](072-statrs-discrete-uniform.md)).

`Bernoulli::inverse_cdf` (added 2026-12-01, part 48) is the same
default search: 7 of its 718 points fail (list `BERNOULLI_PPF`), all where
the rounded cdf(0) = 1 - p equals or passes q, so it returns 0 where the
quantile is 1; 6 of them are q = 1 with p at most 2^-54; section
"Bernoulli" below.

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

## NegativeBinomial (added 2026-12-01)

statrs's `NegativeBinomial` does not override `inverse_cdf` either, so it
uses the default search over `NegativeBinomial::cdf`, which is
`beta_reg(r, k + 1, p)` (findings 019 and 070). In this section q is the
probability level, r the number of successes and p the success
probability. 28 of the 1124 points of `reference/data/nbinom_ppf.jsonl`
that are not tagged pole fail (tolerance 0; list `NBINOM_PPF`), in four
groups:

1. **Upper tail** (16 points, q = 1 - 1e-15, r from 0.01 to 1e5): off by 1
   to 2,001, as for Poisson: 4 instead of 5 at r = 1, p = 0.999, and
   102432768 instead of 102430767 at r = 1e5, p = 0.001.
2. **Lower tail, q = 5e-324** (4 points, r = 1e3 and 1e5): off by 3 to
   1,394 in either direction (83528 instead of 83531 at r = 1e5, p = 0.5).
   The cdf there is a subnormal number: it returns the same value, 5e-324,
   for every count over a long run (all of 83528 to 83531 at r = 1e5,
   p = 0.5), so the search cannot tell where q is crossed.
3. **Panics** (4 points, p = 1e-10 with r = 0.01, 0.5, 1 and 10, q = 0.95,
   0.1, 0.01 and 1e-20): "called `Option::unwrap()` on a `None` value", no
   answer where the quantile is 3.4e7 to 4.5e8.
4. **Middle, wrong count** (4 points, r = 1e5, p = 0.001, q from
   0.4999999999 to 0.6): off by 1 or 2 (99899666 instead of 99899667 at
   q = 0.5), where the cdf is 6.5e-7 too large (finding 019).

Every other point passes, among them all at q = 0, every point with p = 1
(where statrs returns 0, which is right at every level) and every point
with r <= 10 and p >= 0.001 apart from the upper tail. The 42 points at
q = 1 with p < 1 (statrs returns `u64::MAX`, the true answer is +inf) are
finding 069.

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{DiscreteCDF, NegativeBinomial};

fn main() {
    let nb = |r: f64, p: f64| NegativeBinomial::new(r, p).unwrap();
    println!("{:?}", nb(1.0, 0.999).inverse_cdf(0.999999999999999)); // should be 5
    println!("{:?}", nb(1.0, 0.999).cdf(4)); // 0.999999999999999 = q, true value 1 - 1e-15
    println!("{:?}", nb(1e5, 0.5).inverse_cdf(5e-324)); // should be 83531
    println!("{:?}", nb(1e5, 0.001).inverse_cdf(0.5)); // should be 99899667
    println!("{:?}", nb(1e5, 0.001).cdf(99_899_666)); // 0.5000002, true value below 0.5
    println!("{:?}", nb(1e5, 0.001).inverse_cdf(0.999999999999999)); // should be 102430767
    println!("{:?}", nb(0.01, 1e-10).cdf(33_626_368)); // larger than the next line, though k is smaller
    println!("{:?}", nb(0.01, 1e-10).cdf(33_626_624));
    println!("{:?}", nb(0.01, 1e-10).inverse_cdf(0.95)); // should be 33626240; panics
}
```

This is the program that was run (release and debug mode give the same
output: 4, 0.999999999999999, 83528, 99899666, 0.5000002328602063,
102432768, 0.9500000422696836, 0.9500000420292873, then the panic at
`src/distribution/mod.rs:290`). The true cdf values at the last two counts
are 0.9500000362 and 0.9500001083, increasing as they must.

| r | p | q | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|---|
| 1 | 0.999 | 1 - 1e-15 | 4 | 5 | 4 |
| 1e5 | 0.5 | 5e-324 | 83528 | 83531 | 83534 |
| 1e5 | 0.001 | 0.5 | 99899666 | 99899667 | 99899667 |
| 1e5 | 0.001 | 1 - 1e-15 | 102432768 | 102430767 | 102433043 |
| 0.01 | 1e-10 | 0.95 | panic | 33626240 | 33626240 |
| 10 | 1e-10 | 1e-20 | panic | 454748627 | 454748627 |

Second opinion: SciPy (`scipy.stats.nbinom.ppf`) agrees with mpmath in the
middle but is wrong in both tails (it fails 74 of the 1124 points), so the
second route is mpmath's: `reference/tests/test_functions.py` checks at 9
quantiles (among them r = 1e5, p = 0.5 at q = 5e-324 and 1 - 1e-15,
r = 10, p = 1e-10 at q = 1e-20) that the tail values on both sides of the
generator's answer, taken from the cdf and sf routes (incomplete beta),
enclose q (or 1 - q in the upper half), and at every r = 1 point that the
answer equals the closed form ceil(log1p(-q) / log1p(-p)) - 1. At r = 1,
p = 0.999 by hand: S(4) = (1 - p)^5 = 1e-15 is above 1 - q = 9.99e-16 and
S(5) = 1e-18 is below it, so the quantile is 5.

### Checklist for the NegativeBinomial points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: the generator bisects on whole counts with the cdf
   route below q = 1/2 and the sf route above, from a bracket grown around
   a Cornish-Fisher start, requires mpmath at 50 and 100 digits to agree,
   and refuses any q within 1e-9 (relative) of a step of the cdf (130 grid
   points left out); the bracket and closed-form tests above tie it to the
   tail routes.
3. **Second opinion**: see above.
4. **Off-grid**: 1,000 random points (Python `random.Random(20261219)`):
   r = 10^u with u uniform in [-2, 5]; p = 10^v with v uniform in [-10, 0]
   for half of them, 1 - 10^w with w uniform in [-12, -0.3] for a quarter
   and uniform in (0, 1) for the rest (to 6 significant digits, p < 1); q is
   10^v with v uniform in [-323.3, -1] for a third, 1 - 10^w with w uniform
   in [-15.9, -1] for a third and uniform in (0, 1) for the rest; points
   within the 1e-9 margin redrawn (129). 152 fail:
   - 77 **panic**, all with p <= 1.65e-4 and quantiles from 5.9e7 to 8.3e11,
     at every kind of q;
   - 60 with q within 1e-8 of 1, off by 1 to 4,768,812, from quantile 82
     (r = 0.0198, p = 0.293, q = 1 - 3e-16: 81 instead of 82);
   - 7 with q from 7e-323 to 1.7e-120 and 8 in the middle, off by 1 or 2,
     all with quantiles of 2,324 or more.
   Of the 792 points with a quantile below 1e6, 22 fail: 20 in the upper
   tail and 2 with q below 1e-300.
5. **Root cause**: the default search compares only the cdf with q.
   - **Upper tail:** as for Poisson; at r = 1, p = 0.999 the true
     cdf(4) = 1 - 1e-15 rounds to q itself, so the search stops at 4.
     Comparing `sf` with 1 - q would find 5 (statrs's `sf` has its own
     problems for p below about 1e-8, finding 070, cause 3).
   - **Lower tail, q = 5e-324:** the cdf values next to the quantile are
     subnormal, so statrs's cdf, even where its relative accuracy would
     otherwise be fine, is the same double over many counts; as for
     Binomial, only a comparison in a wider range (for example of
     logarithms) gets these right.
   - **Panics and wrong middle counts:** as for Binomial,
     `integral_bisection_search` returns `None` when the cdf at the midpoint
     is not between its values at the ends, and `inverse_cdf` unwraps it.
     At p = 1e-10 the cdf's shapes are r and k + 1 = 3e7 to 5e8, where
     `beta_reg` is off by about 6e-9 relative (finding 019), enough to make
     it decrease between neighbouring bisection points (the two cdf lines
     in the program). At r = 1e5, p = 0.001 the cdf is off by 6.5e-7 at the
     median, which moves the answer by 1 or 2.

## Hypergeometric (added 2026-12-01)

`Hypergeometric::inverse_cdf` (`reference/data/hypergeom_ppf.jsonl`, 667
points, 25 (N, K, n) from (2, 1, 1) to (1e18, 5e17, 50) times 27 levels
from 0 to 1, tolerance 0) fails at 61 points. 59 of them give the true
quantile when statrs's search is run on a correctly rounded cdf, so they
are finding 052 (statrs's cdf); the other 2 fail even then, through the
upper-tail problem of this finding (list `HYPERGEOM_PPF_SEARCH`):

1. N = 1e5, K = 3e4, n = 2e4, q = 1 - 1e-15: 6382 instead of 6463
   (6462 with an accurate cdf; statrs's own cdf, 3e-11 off there, moves it
   further).
2. N = 1e18, K = 10, n = 100, q = 1 - 1e-15: 0 instead of 1. The true
   F(0) is 1 - 1.0e-15, whose nearest double is q itself, so
   `p <= cdf(min)` returns 0 at once (statrs's cdf(0) is 1.0, finding 052,
   which gives the same answer).

No point below q = 1 - 1e-15 fails through the search, and no point at
q = 0 or q = 1 fails at all apart from three at N = 1e18 (finding 052).

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{DiscreteCDF, Hypergeometric};

fn main() {
    let h = |n: u64, k: u64, d: u64| Hypergeometric::new(n, k, d).unwrap();
    println!("{:?}", h(100_000, 30_000, 20_000).inverse_cdf(0.999999999999999)); // should be 6463
    println!("{:?}", h(1_000_000_000_000_000_000, 10, 100).inverse_cdf(0.999999999999999)); // should be 1
    println!("{:?}", h(1_000_000_000_000_000_000, 10, 100).cdf(0)); // true value 1 - 1e-15
}
```

This is the program that was run (release and debug mode give the same
output: 6382, 0, 1.0).

| N | K | n | q | Crate | Accurate cdf, statrs's search | mpmath (true value) | SciPy |
|---|---|---|---|---|---|---|---|
| 1e5 | 3e4 | 2e4 | 1 - 1e-15 | 6382 | 6462 | 6463 | 6456 |
| 1e18 | 10 | 100 | 1 - 1e-15 | 0 | 0 | 1 | (not called) |

Second opinion: SciPy (`scipy.stats.hypergeom.ppf`) is wrong at the first
row too (it fails 28 of the 586 quantile points where it is called: 22 at
q = 0, where it returns one below the support by its own convention, 5 at
q = 1 - 1e-15 and 1 at q = 5e-324), so the check is mpmath's sf route:
1 - q = 9.992e-16 as a double, and S(6462) = 1.029e-15 is above it while
S(6463) = 8.96e-16 is below, so the quantile is 6463; at N = 1e18,
S(0) = 1.0e-15 is above 1 - q and S(1) = 4.5e-31 below, so it is 1.
`reference/tests/test_functions.py` checks at 6 quantiles (among them the
first row) that the tail values on both sides of the generator's answer,
from the cdf and sf routes, enclose q (or 1 - q), and every quantile with
N <= 1000 against exact cdf fractions.

### Checklist for the Hypergeometric points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: see finding 052, section "Hypergeometric
   datasets" (bisection on whole numbers with the cdf route below 1/2 and
   the sf route above, q within 1e-9 of a step refused, mpmath at 50 and
   100 digits agreeing).
3. **Second opinion**: see above.
4. **Off-grid**: the 600 random quantiles of finding 052
   (`random.Random(20261223)`). 76 fail; 2 of them still fail with an
   accurate cdf: (24081, 16943, 6207) at q = 1 - 9e-16 (a panic; 4611
   instead of 4612 with an accurate cdf) and (4511972126, 503311687, 34) at
   q = 1 - 6e-16 (14; 23 instead of 24 with an accurate cdf), both with q
   within 1e-15 of 1, as on the grid.
5. **Root cause**: as for Poisson, the search compares only the cdf with
   q, and next to 1 a correctly rounded cdf equals q one count before the
   quantile; comparing `sf` with 1 - q (as the generator does) finds it,
   once statrs's `sf` is accurate (finding 052).

## DiscreteUniform (added 2026-12-01)

`DiscreteUniform::inverse_cdf` (`reference/data/randint_ppf.jsonl`, 323
points, 20 supports a..=b from (0, 0) to (-2^63, 2^63 - 1024) times 27
levels from 0 to 1, tolerance 0) fails at 41 points. 4 of them give the
true quantile when statrs's search runs on a correctly rounded cdf, so
they are finding [072](072-statrs-discrete-uniform.md) (statrs's cdf);
the other 37 fail even then (list `RANDINT_PPF_SEARCH`):

1. **Bracket overflow** (18 points, every level above 1/4097 at
   (2^62, 2^62 + 4096)): the search doubles an upper bound from 2 while
   cdf(ub) < q. When the quantile is above 2^62, the doubling passes 2^62
   and `ub *= 2` overflows `i64`: "attempt to multiply with overflow" in a
   debug build. In a release build it wraps to i64::MIN, whose cdf is 0,
   then to 0, whose cdf is 0 too (the support starts at 2^62), and the
   loop never ends.
2. **Midpoint overflow** (18 points, every level above 1/4097 at
   (-2^62 - 4096, -2^62)): `integral_bisection_search` takes
   `(lb + ub) / 2`. When both ends of the bracket are below -2^62 (or
   both above 2^62), the sum leaves `i64`: "attempt to add with overflow"
   in a debug build. In a release build the wrapped midpoint lands on the
   other side of 0 and the search does not return.
3. **Upper tail** (1 point, (0, 1e15) at q = 1 - 1e-15): 999999999999999
   instead of 1e15. The true F(1e15 - 1) = 1 - 1/(1e15 + 1) rounds to q
   itself, so the cdf-only comparison stops one count early, as for
   Poisson.

Levels at or below cdf(a) = 1/n return a at once and q = 1 returns b, so
those points pass at every support.

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{DiscreteCDF, DiscreteUniform};

fn main() {
    let u = |a: i64, b: i64| DiscreteUniform::new(a, b).unwrap();
    println!("{:?}", u(0, 1_000_000_000_000_000).inverse_cdf(0.999999999999999)); // should be 1000000000000000
    println!("{:?}", u(0, 1_000_000_000_000_000).cdf(999_999_999_999_999)); // true 1 - 1/(1e15 + 1)
    println!("{:?}", u(1 << 62, (1 << 62) + 4096).inverse_cdf(0.5)); // should be 2^62 + 2048 = 4611686018427389952
}
```

This is the program that was run. `cargo run` (debug) prints
999999999999999 and 0.999999999999999 and then panics: "attempt to
multiply with overflow" at `src/distribution/mod.rs:287`. `cargo run
--release` prints the same two lines and then does not return (stopped
after 20 s). With `u(-4671483375158600704, -4671483375157473669)` at
q = 0.9999999999998865 (a point of the random check below) the debug
build panics with "attempt to add with overflow" at
`src/distribution/internal.rs:25` and the release build does not return
either.

| a | b | q | Crate (debug) | Crate (release) | mpmath (true value) | SciPy |
|---|---|---|---|---|---|---|
| 0 | 1e15 | 1 - 1e-15 | 999999999999999 | same | 1e15 | 999999999999999 |
| 2^62 | 2^62 + 4096 | 0.5 | panic | no answer | 2^62 + 2048 | 4.61168601842739e18 (as a double) |
| -2^62 - 4096 | -2^62 | 0.5 | panic | no answer | -2^62 - 2048 | -4.61168601842739e18 (as a double) |

Second opinion: SciPy (`scipy.stats.randint.ppf`) agrees with mpmath at
the panic points (as doubles) but is wrong at the first row; there the
check is exact: 1 - q = 9.992e-16 as a double, S(1e15 - 1) =
1/(1e15 + 1) = 9.99999999999999e-16 is above it and S(1e15) = 0 below,
so the quantile is 1e15. `reference/tests/test_functions.py` checks every
quantile of the dataset against exact fractions (the smallest k >= a with
(k - a + 1)/n >= q).

### Checklist for the DiscreteUniform points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: see finding 072 (exact fractions rounded once,
   mpmath at 50 and 100 digits agreeing, q within 1e-9 of a step
   refused).
3. **Second opinion**: see above.
4. **Off-grid**: the 1,000 random quantiles of finding 072
   (`random.Random(20261225)`). 109 fail; 44 of them still fail when
   statrs's search runs on a correctly rounded cdf (a Python copy of the
   search, scratch, not committed): 9 panics (5 with the quantile above
   2^62, 4 below -2^62) and 35 wrong values, off by -197 to 127. All 35 lie
   where the steps 1/n of the cdf are finer than the spacing of doubles
   next to q (n ulp(q) >= 1/2: wide supports, or q near 1), 9 of them with
   q within 1e-13 of 1; there no search on a double cdf can tell
   neighbouring counts apart. Of the 11 other points in that zone, 2
   panic, 4 are finding 072 and 5 come out right by chance.
5. **Root cause** (from the source, `src/distribution/mod.rs` and
   `src/distribution/internal.rs`): the bracket `ub` starts at 2 and is
   doubled with `*=`, and the midpoint is `(lb + ub) / 2`, both in the
   count type, so for `i64` counts beyond +-2^62 they overflow; and the
   search compares only the cdf, in doubles. The quantile has a closed
   form, a - 1 + max(1, ceil(q n)) with q n formed exactly (q is a double,
   n at most 2^64), which a `DiscreteUniform` override could use; a
   midpoint `lb + (ub - lb) / 2` and a bracket that stops at `max` would
   remove the overflows of the default search.

## Bernoulli (added 2026-12-01)

`Bernoulli::inverse_cdf` (`reference/data/bernoulli_ppf.jsonl`, 718
points, 27 success probabilities p from 0 to 1 times the 27 levels from 0
to 1, tolerance 0; the quantile is 0 or 1) fails at 7 points (list
`BERNOULLI_PPF`). `Bernoulli` delegates `pmf`, `ln_pmf` and `sf` to
`Binomial(p, 1)` but has its own `cdf` (1 - p at k = 0, 1 above), and it
uses the default search, whose first test is `q <= cdf(min)`: it returns
0 whenever q is at most the rounded 1 - p, before it looks at q = 1.

1. **q = 1 with p at most 2^-54** (6 points: p = 5e-324, 1e-300, 1e-100,
   1e-20, 1e-17 and 2^-54): 1 - p rounds to 1, so `cdf(0)` is 1 and the
   search returns 0. The true quantile at q = 1 is 1, the smallest count
   whose cdf reaches 1, because the true cdf(0) = 1 - p is below 1 for every
   p > 0. Only p = 0 has quantile 0 there (statrs returns 0, right). The
   double after 2^-54 already rounds 1 - p to 1 - 2^-53, and from there q = 1
   returns 1.
2. **Upper tail** (1 point, p = 1e-15, q = 1 - 1e-15): the double q is
   0.999999999999999 = 1 - 9.992e-16, above the true cdf(0) = 1 - 1e-15,
   so the quantile is 1; the rounded 1 - p is that same double, so the
   cdf-only comparison returns 0, as for Poisson. This needs q to fall
   between 1 - p and its rounded value, a window of at most 1.1e-16, so it is
   rare off the grid.

The cdf itself is right at every point (1 - p rounded once is within half
an ulp of the truth); the failures are the search comparing q with that
rounded value next to 1. Every other point passes, the 24 other q = 1
points included.

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Bernoulli, DiscreteCDF};

fn main() {
    let b = |p: f64| Bernoulli::new(p).unwrap();
    println!("{:?}", b(1e-20).inverse_cdf(1.0)); // should be 1
    println!("{:?}", b(1e-20).cdf(0)); // 1.0, true 1 - 1e-20
    println!("{:?}", b(1e-15).inverse_cdf(0.999999999999999)); // should be 1
    println!("{:?}", b(1e-15).cdf(0)); // 0.999999999999999 = q, true 1 - 1e-15
}
```

This is the program that was run (with finding 067's Bernoulli lines;
release and debug mode give the same output: 0, 1.0, 0, 0.999999999999999).

| p | q | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|
| 1e-20 | 1 | 0 | 1 | 1 |
| 5e-324 | 1 | 0 | 1 | 1 |
| 1e-15 | 1 - 1e-15 | 0 | 1 | 0 |

Second opinion: SciPy (`scipy.stats.bernoulli.ppf`) agrees with mpmath at
the q = 1 points and is wrong at the last row; there the check is exact:
1 - q = 9.992007221626409e-16 as a double, S(0) = p = 1e-15 is above it and
S(1) = 0 below, so the quantile is 1. `reference/tests/test_functions.py`
checks every quantile of the dataset against exact fractions (the smallest
k >= 0 with F(k) >= q, a double being a dyadic fraction).

### Checklist for the Bernoulli points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: the values are 0 and 1 from exact comparisons of q
   with 1 - p (mpmath `fsub` with `exact=True`, the same at 50 and 100
   digits), tested against exact fractions at every point and against the
   tail values on both sides of each quantile; q within 1e-9 of a step is
   refused (11 points left out).
3. **Second opinion**: see above.
4. **Off-grid**: 2,000 random quantiles (`random.Random(20261227)`): p is
   10^v with v uniform in [-320, 0] for half (6 significant digits),
   1 - 10^w with w uniform in [-16, 0] for a quarter and uniform in (0, 1)
   for the rest; q is 1 for 10%, 0 for 5%, 1 - 10^w for 40% and uniform for
   the rest; truth by exact fractions. 79 fail, every one at q = 1 with 1 - p
   rounding to 1 (largest p 1.04e-29); no failure of group 2 came up
   (its window is too narrow to hit at random).
5. **Root cause** (from the source, `src/distribution/mod.rs` and
   `src/distribution/bernoulli.rs`): the default search tests
   `p <= self.cdf(self.min())` before `p == 1`, and compares only with the
   cdf in doubles, where cdf(0) = `1. - p` is rounded. A `Bernoulli`
   override comparing q with 1 - p exactly (q <= 1 - p, that is
   1 - q >= p, both sides exact for doubles at q >= 1/2) would be right
   everywhere; so would testing q = 1 first.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 100 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `DiscreteUniform` | `inverse_cdf(cdf(x))` round trip | 27 | `PROPERTIES_DISCRETE_UNIFORM` |
| `NegativeBinomial` | `inverse_cdf(cdf(x))` round trip | 73 | `PROPERTIES_NEGATIVE_BINOMIAL` |

## Fix

Milestone 7, part 77 (2026-12-13): patch 0005 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch))
rewrites the default `DiscreteCDF::inverse_cdf`. It finds the least k
with cdf(k) >= p by a bracket that doubles from 2 and stops at `max`, and
a bisection that needs only the comparison to be monotone and never adds
the bracket's ends (`integral_quantile`, `integral_search`; written from
the definition of the quantile). Above the median it checks that answer
with the survival function, sf(k) <= 1 - p and sf(k - 1) > 1 - p, and
searches again on sf when the check fails. At p = 1 it returns `min`
where sf(min) is 0 and `max` otherwise. This removes the upper-tail cause
(the rounded cdf reaching p early), the panics (the bisection's `None`
unwrapped where the rounded cdf is not monotone), the overflows beyond
2^62 and the Bernoulli cases (p <= cdf(min) where cdf(min) rounds to 1).
Verified as `statrs_fix::distribution::Poisson`, `Binomial`,
`NegativeBinomial`, `Hypergeometric`, `DiscreteUniform` and `Bernoulli`
`::inverse_cdf` ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)).
Of the 120 points of this finding:

- **92 pass:** `POISSON_PPF` 4 of 8, `BINOM_PPF` 29 of 38, `NBINOM_PPF`
  24 of 28, `HYPERGEOM_PPF_SEARCH` 1 of 2, `RANDINT_PPF_SEARCH` 27 of 37
  and all 7 of `BERNOULLI_PPF`.
- **11 now fail through another finding's cause:** the second
  `HYPERGEOM_PPF_SEARCH` point (N = 1e18, K = 10, n = 100,
  q = 1 - 1e-15) is statrs's wrong sf (finding 052), and 10
  `RANDINT_PPF_SEARCH` points with supports at +-2^62 are statrs's cdf
  rounding beyond 2^53 (finding 072), which the overflow hid before.
- **17 still fail, all at q = 5e-324:** `POISSON_PPF` 4 (lambda = 1e4,
  1e5, 1e6, 1e8), `BINOM_PPF` 9 and `NBINOM_PPF` 4. Two more
  `NegativeBinomial` points at q = 5e-324 now fail ((r, p) = (1e3, 0.1)
  and (1e5, 0.9)), so 19 remain, the lists `POISSON_PPF`, `BINOM_PPF` and
  `NBINOM_PPF` in `crates/check-statrs-fix/src/expected.rs`. The cause is
  group 2 above ("Lower tail, tiny p") and no search can remove it: a
  correctly rounded cdf already returns 5e-324 once the true cdf reaches
  2.47e-324, so from the doubles the search sees, the true quantile and
  the count before it look alike. Fixing it needs the cdf's logarithm or
  a scaled cdf, which statrs does not have.

The 20 `Poisson` and 42 `NegativeBinomial` points at q = 1 (finding 069)
are unchanged. Comparing sf with 1 - p above the median also makes
`Hypergeometric` consult statrs's sf, which is wrong at N = 1e18 (finding
052): 18 points at N = 1e18 with q from 0.5000000001 up ((K, n) =
(10, 100) and (1000, 1000)) that the cdf search answered correctly now
fail through finding 052; see that finding. The 27 `hypergeom_ppf` points
with n = 1e6 are left out of the fix crate's check because statrs's sf
sums every term and takes about 0.1 s a call; they were run once with the
fix in this part and all pass.

The property checks were rerun once with statrs patched by 0001 to 0005
(`check-statrs` with a local `[patch.crates-io]`, not committed): all 100
property points of this finding pass (the `DiscreteUniform` 27 and
`NegativeBinomial` 73 round trips).

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch): with the
new cdf of `Hypergeometric` (finding 052) two more points at q = 5e-324 fail, which
0.19.1 gets right because its cdf is wrong there: (N, K, n) = (1e5, 3e4, 2e4) gives 3841 instead of 3842, and
(1e9, 5e8, 1e4) 3100 instead of 3101. The true cdf at the count returned is 0.57 and 0.83 times 5e-324, so its nearest
double is 5e-324. That is the cause described above, and 21 points remain now (list
`HYPERGEOM_PPF` in `crates/check-statrs-fix/src/expected.rs`). The 27 points with n = 1e6 are in the check now.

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
