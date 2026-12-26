# 077: statrs Categorical pmf, ln_pmf, cdf and sf return 0, NaN or 1 where the weights add up past the largest double, sf loses small tails to 1 - cdf, and ln_pmf takes the log of a rounded pmf

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Categorical`,
  methods `pmf` and `ln_pmf` of `Discrete`, `cdf` and `sf` of
  `DiscreteCDF`)
- **Severity:** high (silently wrong answers: for the weights (1e308, 1e308)
  `pmf(0)` and `cdf(0)` are 0 instead of 0.5 and `sf(0)` is 1; for (1, 1e-20)
  `sf(0)` is 0 instead of 1e-20), plus NaN for `cdf` and `sf`
- **Status:** approved (Claude, checklist complete, 2026-12-05). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 5 of 168 points of `reference/data/categorical_pmf.jsonl`,
  12 of 168 of `categorical_logpmf.jsonl`, 5 of 168 of `categorical_cdf.jsonl`
  and 14 of 168 of `categorical_sf.jsonl` (tolerance 1e-13 each). The exact
  lists are `CATEGORICAL_PMF`, `CATEGORICAL_LOGPMF`, `CATEGORICAL_CDF` and
  `CATEGORICAL_SF` in `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Three causes:
  1. **The sum of the weights overflows** (5 points of each function, on the
     grid's two vectors whose sum is above the largest double,
     (1e308, 1e308) and (M, 1, M) with M = 1.7976931348623157e308).
     `Categorical::new` accepts any finite weights, adds them up in doubles
     and divides every weight and running sum by that sum, which is inf:
     `pmf` and the stored cdf are 0 (inf / inf = NaN for the last running
     sum), so `pmf` is 0 at every category (true 0.5, 2.8e-309, 0.5),
     `ln_pmf` is -inf, `cdf` is 0 below the last category and NaN at it, and
     `sf` = 1 - `cdf` is 1 or NaN. Past the last category the answers are
     right (0, 1 and 0 come before the stored values are read). Every
     weight vector whose sum overflows is affected, at every category.
  2. **`sf` is 1 - `cdf`** (the trait's default; 9 points). Where the tail
     beyond k is small next to the total, the rounded cdf is 1 or within a
     few ulps of it and the difference keeps none of the tail's digits:
     `sf(0)` is 0 instead of 1e-20 at (1, 1e-20), and instead of 3.0e-16,
     2.0e-16 and 1.0e-16 at (1e16, 1, 1, 1) for k = 0, 1, 2; 2.0e-10 is
     8.3e-8 off at (1, 1e-10, 1e-10).
  3. **`ln_pmf` is `pmf(k).ln()`** (7 points). Where the pmf is near 1 its
     rounding error is all that is left of the logarithm: 0 instead of
     -1e-20 at (1, 1e-20), k = 0 and (1e-20, 1), k = 1, instead of
     -2.2e-16 at (1, 2^-53, 2^-53) and -3.0e-16 at (1e16, 1, 1, 1), and
     8.3e-8 off at (1, 1e-10, 1e-10) (6 points); where the pmf is below the
     smallest double it is ln 0 = -inf instead of -1381.55 at
     (1e-300, 1e300), k = 0 (1 point).

  Every other point passes (worst 3.3e-16 for `pmf` and `cdf`, 8.6e-16 for
  `sf`, 2.2e-16 for `ln_pmf`). Off the grid the same three causes are the
  only failures (see the checklist).

The quantile, `inverse_cdf`, has failures of its own:
[finding 078](078-statrs-categorical-inverse-cdf.md).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 077: statrs 0.19.1 Categorical pmf, ln_pmf, cdf and sf.
use statrs::distribution::{Categorical, Discrete, DiscreteCDF};

fn main() {
    // The weights add up to 2e308, above the largest double.
    let c = Categorical::new(&[1e308, 1e308]).unwrap();
    println!("A pmf(0)    = {:e}", c.pmf(0)); // true 0.5
    println!("B ln_pmf(0) = {:e}", c.ln_pmf(0)); // true -0.6931471805599453
    println!("C cdf(0)    = {:e}", c.cdf(0)); // true 0.5
    println!("D cdf(1)    = {:e}", c.cdf(1)); // true 1
    println!("E sf(0)     = {:e}", c.sf(0)); // true 0.5
    // A small last weight: sf is 1 - cdf, and ln_pmf is ln of the rounded pmf.
    let c = Categorical::new(&[1.0, 1e-20]).unwrap();
    println!("F sf(0)     = {:e}", c.sf(0)); // true 1e-20
    println!("G ln_pmf(0) = {:e}", c.ln_pmf(0)); // true -1e-20
    let c = Categorical::new(&[1.0, 1e-10, 1e-10]).unwrap();
    println!("H sf(1)     = {:e}", c.sf(1)); // true 9.999999998e-11
    // A probability below the smallest double: ln of 0.
    let c = Categorical::new(&[1e-300, 1e300]).unwrap();
    println!("I ln_pmf(0) = {:e}", c.ln_pmf(0)); // true -1381.5510557964274
}
```

Output (debug and release builds alike):

```
A pmf(0)    = 0e0
B ln_pmf(0) = -inf
C cdf(0)    = 0e0
D cdf(1)    = NaN
E sf(0)     = 1e0
F sf(0)     = 0e0
G ln_pmf(0) = 0e0
H sf(1)     = 1.000000082740371e-10
I ln_pmf(0) = -inf
```

## Expected

| w, k | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| (1e308, 1e308), 0 (`pmf`) | 0 | 0.5 | NaN | 1 |
| (1e308, 1e308), 0 (`ln_pmf`) | -inf | -0.6931471805599453 | NaN | inf |
| (1e308, 1e308), 0 (`cdf`) | 0 | 0.5 | NaN | 1 |
| (1e308, 1e308), 1 (`cdf`) | NaN | 1 | NaN | NaN |
| (1e308, 1e308), 0 (`sf`) | 1 | 0.5 | NaN | 1 |
| (1, 1e-20), 0 (`sf`) | 0 | 1e-20 | 0 | 1 |
| (1, 1e-20), 0 (`ln_pmf`) | 0 | -1e-20 | 0 | 1 |
| (1, 1e-10, 1e-10), 1 (`sf`) | 1.000000082740371e-10 | 9.999999998e-11 | 1.000000082740371e-10 | 8.3e-8 |
| (1e-300, 1e300), 0 (`ln_pmf`) | -inf | -1381.5510557964274 | -inf | inf |

Second opinion: SciPy (`scipy.stats.rv_discrete` on the weights divided by
their double sum) is wrong at every row: it refuses weights whose sum
overflows (the probabilities do not add up to 1; recorded as NaN), its
`sf` is 1 - `cdf` and its `logpmf` the log of the rounded probability. So
the table was checked with Python's exact `fractions` (every value is a sum
of exact doubles over another, or its logarithm) and with a second mpmath
route: in `reference/tests/test_functions.py` the generator's routes are
tested against exact rationals at every grid point (cdf + sf = 1, pmf =
F(k) - F(k - 1), the pmf sums to 1), against mpmath's floating sums and one
division, and the logarithm against log(w_k) - log(sum) at 2200 bits.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: mpmath at 50 and 100 digits round to the same
   double at every point (the generator enforces this); the routes, exact
   fractions rounded once and log1p of the exact tail near 1, are tested as
   described under "Expected".
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random (w, k, method) (Python
   `random.Random(20261232)`): 1 to 8 weights, each 0 (15%), uniform in
   [1e307, M] (5%), a tiny value 2^-e u with e in [1000, 1074] and u
   uniform in [0, 1) (5%), or 2^e u with e in [-80, 80] and u in [1, 2);
   15% of the vectors are small whole numbers 0 to 3 instead; k uniform in
   0..=n or 10 or 1e6; the method `pmf`, `ln_pmf`, `cdf` or `sf` at random.
   statrs's values come from a release build of a fresh project; the truth
   from the generator's routes. 103 points fail: 8 where the double sum
   of the weights overflows, 52 `sf` points where the tail is small next
   to the total, 30 `ln_pmf` points with the pmf above 1/2 and 13 with the
   pmf below the smallest double. No other point fails.
5. **Root cause** (from the source, `src/distribution/categorical.rs`):
   `new` sums the weights as `prob_sum += p` with no check that the sum is
   finite and stores `prob / prob_sum` and `cdf_sum / prob_sum`; `pmf` and
   `cdf` read those values; `sf` is not overridden, so it is the
   `DiscreteCDF` default `1 - self.cdf(x)`; `ln_pmf` is
   `self.pmf(x).ln()`. Confirmed with a copy that divides the weights by
   the largest one before summing, sums the weights after k for `sf`, and
   takes ln of the pmf where it is at most 1/2 and normal, ln(w_k) - ln(sum)
   where it underflows and ln_1p(-(sum of the other weights) / sum) above
   1/2: it passes every grid point of the four datasets and all 3,000
   random points.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 14 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Categorical` | `cdf + sf = 1` | 2 | `PROPERTIES_CATEGORICAL` |
| `Categorical` | the cdf never decreases | 4 | `PROPERTIES_CATEGORICAL` |
| `Categorical` | the cdf equals the running sum of the pmf | 6 | `PROPERTIES_CATEGORICAL` |
| `Categorical` | the pmf sums to 1 | 2 | `PROPERTIES_CATEGORICAL` |

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Cause 1: the weights are scaled by a power of 2 where their sum needs it (`internal::total_weight`), and every sum keeps its rounding error. Cause 2: the sum after each category is stored too, so `sf` is no difference. Cause 3: `ln_pmf` takes the logarithm of what is missing where the probability is above 1/2, and a stored logarithm where it is no normal number. `new` refuses an infinite weight, with which every probability was 0 or NaN. No signature changes.

- **On the data:** all 5 `pmf`, 12 `ln_pmf`, 5 `cdf` and 14 `sf` points pass, worst 1.9e-16.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it), with weights of all sizes: none of 32,000 values of each is beyond the limits, worst 3.5e-16; the release misses them at 95, 3,475, 120 and 3,456. The third seed first found three values of `ln_pmf` (one here, two in `Multinomial`) that were -inf for a subnormal weight beside weights whose sum overflows; the scale is now applied after the square root that `internal::weight_ratio` stores, and the unit tests hold the case.
- **Speed:** `new` 98 ns instead of 38 for 4 weights and 15 us instead of 5.6 for 1,000; `ln_pmf` 6 ns instead of 5; the rest is the same.
