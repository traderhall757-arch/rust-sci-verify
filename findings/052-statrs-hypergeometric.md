# 052: statrs Hypergeometric pmf is NaN for populations above about 1030, and its pmf, ln_pmf, cdf, sf and inverse_cdf lose digits (none left at a population of 1e18)

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Hypergeometric`:
  `pmf` and `cdf`, seen through `statrs::stats_tests::fisher::fishers_exact`;
  since 2026-12-01 also `pmf`, `ln_pmf`, `cdf`, `sf` and `inverse_cdf`
  checked directly, section "Hypergeometric datasets")
- **Severity:** high (silently wrong answers through it: a two-sided
  Fisher p-value of 0.493 instead of 0.051; one-sided p-values up to
  6.1e-12 off. `pmf` itself is NaN at the most probable value for a
  population of 1900; `cdf` is 3.3e-6 off at a population of 1e9 and
  returns 638 at 1e18; `inverse_cdf` panics)
- **Status:** approved (Claude, checklist complete, 2026-10-30). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 114 of 411 points of `reference/data/fisher_exact.jsonl`
  (tolerance 1e-13), which pass with an accurate pmf and cdf and statrs's
  Fisher code otherwise unchanged.
  The exact list is `FISHER_EXACT_HYPERGEOMETRIC` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Since
  2026-12-01 `Hypergeometric` has datasets of its own, where 216 `pmf`,
  163 `ln_pmf`, 142 `cdf`, 173 `sf` and 59 `inverse_cdf` points fail
  through the same two causes (section "Hypergeometric datasets"). Two causes (section "Root cause"):
  1. **pmf overflow** (8 points, all two-sided; 5 more grid points have it
     together with finding 051's cause 1 and are listed there): `pmf` is a
     ratio of binomial coefficients in double precision, and a coefficient or
     the product of the top two is infinite once it exceeds 1.8e308, so the
     pmf is NaN (inf / inf, or inf x 0 outside the support) or 0 for
     populations from about 1030 values. The two-sided p-value compares
     table probabilities and then returns an arbitrary number: 0.493
     instead of 0.051, 4.8e-13 instead of a value below the smallest double.
  2. **cdf terms from logarithms** (106 points: all 80 one-sided failures, 1e-13
     to 1.5e-12 off on the grid, and 26 two-sided ones; 14 of these also
     pass with finding 051's remedy instead): each term is
     exp(ln C(K, x) + ln C(N - K, n - x) - ln C(N, n)), and the rounding
     error of logarithms of size up to ln(N!) (about 7,300 to 12,400 here) becomes a relative error of the
     term. One-sided failures start at a total of 182 on the grid (135 off
     it).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, DiscreteCDF, Hypergeometric};
use statrs::stats_tests::fisher::fishers_exact;
use statrs::stats_tests::Alternative as A;

fn main() {
    let f = |t: [u64; 4], a: A| fishers_exact(&t, a).unwrap();
    let h = Hypergeometric::new(1900, 1000, 700).unwrap();
    println!("{:?} {:?}", h.pmf(0), h.pmf(368));
    println!("{:?}", f([0, 1000, 700, 200], A::TwoSided));
    println!("{:?}", f([389, 611, 311, 589], A::TwoSided));
    println!("{:?}", Hypergeometric::new(1200, 600, 300).unwrap().cdf(90));
    println!("{:?}", f([90, 510, 210, 390], A::Less));
    println!("{:?}", f([173, 1902, 317, 193], A::Less));
}
```

These are the last lines of the program that was run (the first ones are
in finding 051; release and debug mode give the same output); it gives the
"Crate" column below.

## Expected

| Call | Cause | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|
| pmf(0), N = 1900, K = 1000, n = 700 | - | 0.0 | 0.0 (about 1.7e-336) | 0.0 |
| pmf(368), same | 1 | NaN | 0.03795160236675016 | 0.03795160236675012 |
| Fisher [0, 1000, 700, 200], two-sided | 1 | 4.759526106568046e-13 | 0.0 (below 5e-324) | 0.0 |
| Fisher [389, 611, 311, 589], two-sided | 1 | 0.49280766573914747 | 0.05100887098887347 | 0.05100887098887342 |
| cdf(90), N = 1200, K = 600, n = 300 | 2 | 5.382263667531292e-16 | 5.382263667523354e-16 | 5.382263667523352e-16 |
| Fisher [90, 510, 210, 390], less | 2 | 5.382263667531292e-16 | 5.382263667523354e-16 | 5.382263667523352e-16 |
| Fisher [173, 1902, 317, 193], less (off the grid) | 2 | 1.3668570050659537e-141 | 1.366857005074232e-141 | 1.3668570050742307e-141 |

The first row is right (the true value underflows) and shows that the
NaN is not an underflow. Second opinion: SciPy (`scipy.stats.hypergeom`
and `fisher_exact`) agrees with mpmath within 1.1e-15 at every row above
and within 2.1e-15 at every point of the dataset. The pmf and cdf rows are
exact fractions of binomial coefficients, computed in integer arithmetic.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: as in finding 051 (exact table counts, tested
   against enumeration of labellings and against `mpmath.binomial` at 60
   digits for the largest margins).
3. **Second opinion**: see "Expected".
4. **Off-grid**: the 3,000 random tables of finding 051 (seed 20261030).
   954 fail only through `Hypergeometric`: all 714 failing one-sided points
   (cause 2, 1e-13 to 6.1e-12 off, totals from 135) and 240 two-sided ones,
   38 of which need the pmf remedy (relative errors up to 7.1e217; 3 of
   these have a finite C(N, n), e.g. (1400, 32, 190, 10): statrs's
   search starts at 0, outside the support (1390..1432), where C(1432, x)
   is infinite and C(200, 1590 - x) is 0, so the pmf is inf x 0 = NaN).
5. **Root cause** (from the source, `src/distribution/hypergeometric.rs` and
   `src/function/factorial.rs`, confirmed with the copy of finding 051, bit
   for bit equal to statrs on all grid and random points):
   - **Cause 1:** `pmf` returns `binomial(K, x) * binomial(N - K, n - x) /
     binomial(N, n)`, and `factorial::binomial` is
     `floor(0.5 + exp(ln_factorial(n) - ln_factorial(k) - ln_factorial(n - k)))`,
     +inf once the coefficient exceeds the largest double (C(1030, 515) is
     about 2.9e308). Taking the pmf as the exponential of the log terms that
     `cdf` uses removes the NaN; of the 8 points, 2 then pass and 6 also
     need the cause 2 remedy (5 more need finding 051's remedy as well).
   - **Cause 2:** `cdf` sums exp(ln_binomial(K, i) + ln_binomial(N - K, n - i)
     - ln_binomial(N, n)) for i = 0..=x. The logarithms are large (ln C(1900,
     700) = 1246) and `ln_factorial` above 170 comes from `ln_gamma`, so
     each exponent carries an absolute rounding error of order 1e-12, which
     exp turns into the same relative error. Computing the terms instead by
     the ratio P(x + 1) / P(x) = (K - x)(n - x) / ((x + 1)(N - K - n + x + 1))
     outward from the mode, normalised by their sum, makes every one-sided
     grid point pass, with statrs's pmf left as it is.

   With both remedies and finding 051's, the copy passes every grid and
   random point (worst 3.5e-15).

## Hypergeometric datasets (added 2026-12-01)

Part 46 checks `Hypergeometric` directly, on 25 (N, K, n) from (2, 1, 1)
to (1e18, 5e17, 50) (`reference/data/hypergeom_{pmf,logpmf,cdf,sf,ppf}.jsonl`,
382 points each and 667 quantile points). The same two causes, at larger
populations than Fisher's test reaches, account for:

1. **`pmf`** (216 points, list `HYPERGEOM_PMF`): NaN at 178 points and inf
   at 12, from N = 1900 wherever a binomial coefficient overflows (cause 1),
   including the most probable values; 19 finite values 2.1e-13 to 1.5e-11
   off at N = 1000 to 1e4 (cause 2 inside `factorial::binomial`); 0 at 3
   points at N = 1900 where the true value is 6.7e-321 to 2.6e-278; and 1.0
   at 4 points at N = 1e18 where it is 0.016 to 0.11.
2. **`ln_pmf`** (163 points, list `HYPERGEOM_LOGPMF`; the 25 points above
   the number of draws are finding 071): 1e-13 to 1e-12 off at N = 1000 to
   5000, up to 3.0e-10 at 1e4, 1.1e-9 at 1e6, 3.3e-3 at 1e9 and 3.9e-3 at
   1e12 (relative
   to log pmf values near -1), and at N = 1e18 no correct digits: 0.0
   instead of -1e-15, and positive values at 23 points.
3. **`cdf`** (142 points, list `HYPERGEOM_CDF`): 1.1e-12 to 4.3e-11 off at
   N = 1900 to 1e5, up to 4.5e-9 at 1e6, 3.3e-6 at 1e9, 3.9e-3 at 1e12;
   above 1 at 12 points from N = 1e4 to 1e12 (1.0000000028865883 at
   (1e6, 5e5, 1000), k = 658) and at N = 1e18 values from 10 to 7.2e139
   (11 points) or inf (15).
4. **`sf`** (173 points, list `HYPERGEOM_SF`): the same, from N = 5000;
   above 1 at 44 points from N = 1e4 to 1e6, and at N = 1e18 13 values
   above 1 (6.5e252 where the truth is 1.3e-75) and 15 inf.
5. **`inverse_cdf`** (59 points, list `HYPERGEOM_PPF`): every one of them
   gives the true quantile when statrs's own search is run on a correctly
   rounded cdf (checked by emulating the search), so statrs's cdf is the
   cause. 18 **panic** ("called `Option::unwrap()` on a `None` value") at
   (1000, 500, 500), (1e6, 100, 5e5) and (1e6, 5e5, 1000) for q of 0.9 and
   above, where the cdf goes above 1 before the end of the support and the
   search finds it decreasing; 17 return a wrong count for q of 0.999 and
   above (50 instead of 44 at (100, 50, 50), q = 1 - 1e-15; 10000 instead
   of 5397 at (1e9, 5e8, 1e4)); at N = 1e18 the cdf at 0 is inf or at least
   1, so the search returns 0 at once (24 points, among them q = 1, where
   the answer is the last value of the support). Two more quantiles stay
   wrong with an accurate cdf: finding
   [066](066-statrs-poisson-inverse-cdf.md).

Every other point passes: all with N <= 300 apart from two quantiles at
q = 1 - 1e-15 (N = 100 and 300) and the `ln_pmf` points of finding 071,
all of `cdf` and `sf` below N = 1900, and every point outside the support
for `pmf` (0), `cdf` and `sf` (0 or 1).

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, DiscreteCDF, Hypergeometric};

fn main() {
    let h = |n: u64, k: u64, d: u64| Hypergeometric::new(n, k, d).unwrap();
    println!("{:?}", h(10_000, 9990, 20).pmf(10)); // 6.734673229475612e-29
    println!("{:?}", h(10_000, 100, 9000).pmf(0)); // 9.791751388296586e-103
    println!("{:?}", h(1_000_000_000, 1000, 1000).pmf(0)); // 0.9990004988348729
    println!("{:?}", h(1_000_000_000, 1000, 1000).ln_pmf(0)); // -0.0010000009995011657
    println!("{:?}", h(1_000_000_000_000, 1_000_000, 1_000_000).ln_pmf(0));
    println!("{:?}", h(1_000_000_000_000_000_000, 10, 100).ln_pmf(0));
    println!("{:?}", h(1_000_000_000, 1000, 1000).cdf(0)); // 0.9990004988348729
    println!("{:?}", h(1_000_000_000_000_000_000, 10, 100).cdf(5)); // 1.0
    println!("{:?}", h(1_000_000_000_000_000_000, 1000, 1000).sf(5)); // 1.3477666867716235e-75
    println!("{:?}", h(100, 50, 50).inverse_cdf(0.999999999999999)); // 44
    println!("{:?}", h(1000, 500, 500).cdf(499)); // below 1
    println!("{:?}", h(1000, 500, 500).inverse_cdf(0.9)); // 260; panics
}
```

This is the program that was run (release and debug mode give the same
output, the "Crate" column below, then the panic at
`src/distribution/mod.rs:290`).

| N | K | n | Call | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|---|---|
| 1e4 | 9990 | 20 | `pmf(10)` | 6.734673229578652e-29 | 6.734673229475612e-29 | 6.73467322947561e-29 |
| 1e4 | 100 | 9000 | `pmf(0)` | NaN | 9.791751388296586e-103 | 9.791751388296576e-103 |
| 1e9 | 1000 | 1000 | `pmf(0)` | NaN | 0.9990004988348729 | 0.999000328820412 |
| 1e9 | 1000 | 1000 | `ln_pmf(0)` | -0.001003265380859375 | -0.0010000009995011657 | -0.0009984506839550988 |
| 1e12 | 1e6 | 1e6 | `ln_pmf(0)` | -0.99609375 | -1.0000010000006667 | -0.9960927497588941 |
| 1e18 | 10 | 100 | `ln_pmf(0)` | 0.0 | -1e-15 | (not called) |
| 1e9 | 1000 | 1000 | `cdf(0)` | 0.9989972377215903 | 0.9990004988348729 | 0.9990004989475874 |
| 1e18 | 10 | 100 | `cdf(5)` | 637.9999999999687 | 1.0 | (not called) |
| 1e18 | 1000 | 1000 | `sf(5)` | 6.485253197176023e252 | 1.3477666867716235e-75 | (not called) |
| 100 | 50 | 50 | `inverse_cdf(1 - 1e-15)` | 50 | 44 | 44 |
| 1000 | 500 | 500 | `cdf(499)` | 1.000000000000071 | 1.0 (1 - 3.7e-300) | 1.0 |
| 1000 | 500 | 500 | `inverse_cdf(0.9)` | panic | 260 | 260 |

Second opinion: SciPy (`scipy.stats.hypergeom`) agrees with mpmath at every
row with N <= 1e4, but is itself wrong at the rows with N = 1e9 and 1e12
(1.7e-7, 1.6e-3, 1.1e-10 and 3.9e-3 off): of the 345 points
per dataset where it is called (it does not return within minutes at
N = 1e18 or 1e14, so the generator records NaN there without calling it),
it fails 63 `pmf`, 149 `ln_pmf`, 44 `cdf`, 39 `sf` points, all of the
`pmf`, `cdf` and `sf` ones at N >= 1e6. The second route is therefore exact
arithmetic: `reference/tests/test_functions.py` checks the pmf and log pmf
against exact fractions of integer binomial coefficients at every grid
point with N <= 1e9, the cdf and sf against exact sums of those fractions
wherever the support has at most 1001 points, the pmf route against itself
with K and n exchanged (other log-gamma arguments) at every point including
N = 1e12 and 1e18, and the quantiles against the exact cdf for N <= 1000.
By hand: at N = 1e9, K = n = 1000, P(X = 0) = prod (1 - 1000 / (1e9 - i))
for i < 1000, about exp(-1000^2 / 1e9) = 0.9990005.

### Checklist for the Hypergeometric datasets

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: the log pmf route is a difference of
   `mpmath.loggamma` terms with 100 extra bits; the cdf and sf sum the pmf
   outward from the far end of the shorter tail by the exact ratio of
   neighbouring terms, stopping on a bound (the pmf is log-concave), and the
   other tail is 1 minus that sum; the quantile bisects on whole numbers
   with the cdf below q = 1/2 and the sf above, refusing q within 1e-9
   (relative) of a step (8 grid points left out). mpmath at 50 and 100
   digits rounds to the same doubles at every point; the exact-arithmetic
   tests above tie the routes to integer arithmetic.
3. **Second opinion**: see above.
4. **Off-grid**: 1,000 random points for `pmf`, `ln_pmf`, `cdf` and `sf`
   (Python `random.Random(20261221)`): N = round(10^u) with u uniform in
   [0.5, 18]; K and n each round(N 10^-v) with v uniform in [0, log10 N]
   for half of them and round(N w) with w uniform in (0, 1) for the rest,
   redrawn (549 times) unless one of K, n, N - K, N - n is at most 1e6;
   k = floor(mean + z sd) with z uniform in [-12, 12], clipped to the
   support. `pmf` fails 783 (620 NaN or inf; from N = 237), `ln_pmf` 760
   (from N = 175), `cdf` 668 and `sf` 676 (from N = 941). Below N = 1000
   (238 points) `pmf` fails 29 (worst 1.0e-12), `ln_pmf` 25 (worst 6.6e-11),
   `cdf` and `sf` 1 each (1.2e-12 and 1.0e-12); the worst finite errors
   grow to 2.0e-9 below 1e6, 3.0e-6 below 1e9 and 2.2e-3 below 1e12, and
   above 1e12 `cdf` and `sf` reach 2.4e288 and 7.5e298 and `ln_pmf` 3.0e12.
   600 random quantiles (`random.Random(20261223)`): N up to 1e12, one of
   K, n, N - K, N - n at most 1e4 (redrawn otherwise, or within the 1e-9
   step margin: 299 redraws), q = 10^v with v uniform in [-323.3, -1] for a
   third, 1 - 10^w with w uniform in [-15.9, -1] for a third and uniform in
   (0, 1) for the rest. 76 fail; 74 of them give the true quantile with an
   accurate cdf (24 panics, from N = 5711 and q = 0.011; 50 wrong counts,
   all with q above 0.9996, off by 1 to 6,392, from N = 2418); the other 2
   are finding 066.
5. **Root cause** (from the source, `src/distribution/hypergeometric.rs`,
   `src/function/factorial.rs` and `src/distribution/mod.rs`): every method
   is built from `ln_factorial`, which is a table up to 170 and
   `ln_gamma(x + 1)` above. ln(N!) is about N ln N (2.7e13 at N = 1e12,
   4e19 at 1e18), so each term carries an absolute rounding error of about
   N ln N 2^-53, and the terms cancel to a log pmf of order 1:
   - `ln_pmf` returns the cancelled sum (`ln_binomial` three times): absolute
     error 1e-12 at N = 1e4, 4e-3 at 1e12, thousands at 1e18 (cause 2).
   - `pmf` is `binomial(K, x) binomial(N - K, n - x) / binomial(N, n)`, each
     coefficient `floor(0.5 + exp(...))` of the same differences: the same
     relative error, and inf / inf = NaN once a coefficient overflows
     (cause 1).
   - `cdf` and `sf` sum exp of the cancelled logs term by term (cause 2), so
     their error is the log error, and they can exceed 1.
   - `inverse_cdf` is the default `DiscreteCDF::inverse_cdf`: it returns
     the minimum if q <= cdf(min), doubles an upper bound while
     cdf < q, then bisects and unwraps `integral_bisection_search`, which
     gives `None` when the cdf at a midpoint is not between its values at
     the ends. A cdf above 1 or not monotone (from the rounding above)
     makes it panic or stop early; an inf cdf at the minimum makes it return
     the minimum for every q.

   The remedies of the main section (the pmf as a ratio recurrence from the
   mode instead of log factorials) remove all of these; the 23 `pmf`
   failures at N = 1e3 to 1e4 and those of `ln_pmf` need it as well, since
   the error is in the log terms themselves.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 494 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Hypergeometric` | `cdf + sf = 1` | 182 | `PROPERTIES_HYPERGEOMETRIC` |
| `Hypergeometric` | the cdf never decreases | 8 | `PROPERTIES_HYPERGEOMETRIC` |
| `Hypergeometric` | `inverse_cdf(cdf(x))` round trip | 82 | `PROPERTIES_HYPERGEOMETRIC` |
| `Hypergeometric` | the cdf equals the running sum of the pmf | 207 | `PROPERTIES_HYPERGEOMETRIC` |
| `Hypergeometric` | the pmf sums to 1 | 15 | `PROPERTIES_HYPERGEOMETRIC` |

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The probability is formed from the four counts of the 2 x 2 table (successes and failures, drawn and left): the terms of Stirling's formula, and the deviances of the four counts from their means, each mean in two doubles (Loader (2000)). No coefficient is formed, so none overflows, and no large logarithms cancel. Up to a population of 56, where every coefficient is an exact double, `pmf` is the quotient that it was. `cdf` and `sf` add up the quotients of neighbouring probabilities from x away from the mode; the other tail is 1 minus that one. No signature changes.

- **On the data:** the 188 `pmf`, 163 `ln_pmf`, 142 `cdf`, 173 `sf` and 40 `inverse_cdf` points that parts 1 to 12 left all pass, worst 4.6e-14, 1.8e-15, 2.2e-14 and 2.5e-14 (the quantiles are exact). The 27 quantiles with a million draws, which the check left out because each took up to 10 s, are in it now. Two quantiles at q = 5e-324 that were right are one count too small now: finding [066](066-statrs-poisson-inverse-cdf.md), "Fix". 117 of the 165 points of `fisher_exact` that still failed pass through the new `pmf` and `cdf`; the other 48 are finding 051.
- **Property checks:** all of this finding's points pass.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it): none of 32,000 `pmf`, 32,000 `ln_pmf`, 27,096 `cdf`, 27,096 `sf` and 3,200 quantiles is beyond the limits, worst 9.2e-14, 5.1e-15, 7.2e-14 and 7.1e-14, with populations up to 2^64 - 1; the release misses them at 20,543, 21,061, 8,249, 8,310 and 1,496. 92 distributions with standard deviations from 1e4 to 5e5 (seed 12703): worst 5.0e-14.
- **Speed:** `pmf` 58 to 256 ns instead of 54 to 335, `ln_pmf` 221 to 242 instead of 50 to 169, `cdf` and `sf` 78 ns to 7 us instead of 208 ns to 5.8 ms: they take a few standard deviations of terms, not x of them. At a standard deviation of 2^31 (a population of 2^64, half of it drawn) that would still be about two minutes.

## Notes

Through Fisher's test the population is the table total, so the causes
matter from totals of about 135 (cause 2) and 1030 (cause 1). Called
directly, as a model for sampling without replacement (quality control,
ecology capture-recapture, card games, enrichment tests), the
distribution is used with populations from tens to billions; the error
grows with the population, from 1e-13 at about 1,000 to 1e-6 at 1e9, and
at 1e12 and above nothing `cdf`, `sf` or `ln_pmf` returns can be trusted.
`ln_pmf` above the number of draws panics in a debug build: finding
[071](071-statrs-hypergeometric-ln-pmf.md). Two quantiles that stay wrong
with an accurate cdf are finding
[066](066-statrs-poisson-inverse-cdf.md) (section "Hypergeometric").

Since Milestone 7, part 77 (2026-12-13), the default discrete
`inverse_cdf` in `crates/statrs-fix` (patch 0005, finding 066, section
"Fix") compares statrs's sf with 1 - p above the median. That clears 38
of the 59 `HYPERGEOM_PPF` points of this finding (the quantile search no
longer depends on where the wrong cdf happens to cross p), but 19 points
at N = 1e18 now fail through this finding's sf: 18 with q from
0.5000000001 up and (K, n) = (10, 100) or (1000, 1000), which the cdf
search answered correctly, and one that was finding 066's
(K = 10, n = 100, q = 1 - 1e-15). 40 points of `hypergeom_ppf` fail in
`crates/check-statrs-fix` (list `HYPERGEOM_PPF`), all through this
finding. Part 127 clears them (section "Fix"). The rerun of the property checks with patches
0001 to 0005 found the 41 `inverse_cdf(cdf(x))` round-trip points of this
finding at N = 1e18 passing; the other property points are unchanged,
since `cdf` and `sf` are.

Since part 121 (2026-12-25, patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch))) `pmf` takes its coefficients from the patched
`binomial` (finding 153) and is 0 above the support. That clears 28 of the 216 points of
`HYPERGEOM_PMF`: 19 that had lost digits and the 9 above the support that were NaN. The 188 that
stay (list `HYPERGEOM_PMF` in `crates/check-statrs-fix/src/expected.rs`) are the ones where a coefficient overflows; 4 of them,
with K = 5e17, N = 1e18 and n = 50, gave 1 and are NaN now, because the
coefficients are no longer wrong finite numbers. In the property checks the running sums of the
new pmf are right where this finding's cdf is not, so 3 of them (N = 10,000, K = 9,990, n = 20, k = 10, 18 and 19) differ from the
cdf by up to 7.7e-12, where the errors of both agreed before; exact fractions confirm the sums. Part 127 fixes the rest (section "Fix").
