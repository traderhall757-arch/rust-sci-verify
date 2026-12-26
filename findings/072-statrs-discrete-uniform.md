# 072: statrs DiscreteUniform pmf and ln_pmf overflow on wide supports, and cdf and sf round counts beyond 2^53

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::DiscreteUniform`,
  methods `pmf` and `ln_pmf` of `Discrete`, `cdf` and `sf` of `DiscreteCDF`,
  and through `cdf` the default `DiscreteCDF::inverse_cdf`)
- **Severity:** high (silently wrong answers in a release build: a negative
  probability, NaN, or a cdf off by up to a factor of 40; a panic in a debug
  build)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** two groups, by cause (section "Root cause"):
  1. **Wide supports** (`pmf` and `ln_pmf`): every k in the support when the
     support has more than i64::MAX = 2^63 - 1 points (b - a >= 2^63 - 1).
     45 of the 209 points of `reference/data/randint_pmf.jsonl` and 45 of
     the 209 of `randint_logpmf.jsonl`, at the four wide supports of the
     grid: (-2^63, -1), (-2^63, 0), (-2^62, 2^62) and (-2^63, 2^63 - 1024).
     Lists `RANDINT_PMF` and `RANDINT_LOGPMF` in
     `crates/check-statrs/src/expected.rs`. The test suite runs in a debug
     build, so it sees the panics.
  2. **Counts beyond 2^53** (`cdf` and `sf`, and `inverse_cdf` through
     `cdf`): wherever a, b or k is at least 2^53 in size and the count of
     support points the result depends on is not large compared with the
     spacing of doubles there (128 at 1e18, 1024 near 2^62). The data holds
     doubles, so every grid k is a double and the `cdf` and `sf` checks pass
     at all 209 points; the effect shows on the grid in 4 of the 323 points
     of `randint_ppf.jsonl` (list `RANDINT_PPF`, support
     (1e18, 1e18 + 1024)) and off the grid in `cdf` and `sf` themselves
     (checklist step 4).

The report is [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).
`inverse_cdf` also fails at 37 points through the default search itself
(overflow of its own bracket, and the cdf-only comparison): finding
[066](066-statrs-poisson-inverse-cdf.md), section "DiscreteUniform".

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, DiscreteCDF, DiscreteUniform};

fn main() {
    let u = |a: i64, b: i64| DiscreteUniform::new(a, b).unwrap();
    let far = u(1_000_000_000_000_000_000, 1_000_000_000_000_001_024);
    println!("{:?}", far.cdf(1_000_000_000_000_000_001)); // should be 2/1025 = 0.001951...
    println!("{:?}", far.sf(1_000_000_000_000_000_001)); // should be 1023/1025 = 0.998048...
    println!("{:?}", far.inverse_cdf(0.001)); // should be 1000000000000000001
    println!("{:?}", u(i64::MIN, -1).pmf(-5)); // should be 2^-63 = 1.0842e-19
    println!("{:?}", u(i64::MIN, -1).ln_pmf(-5)); // should be -63 ln 2 = -43.6683
    println!("{:?}", u(i64::MIN, 0).pmf(-5)); // should be 1 / (2^63 + 1) = 1.0842e-19
    println!("{:?}", u(i64::MIN, i64::MAX).pmf(0)); // should be 2^-64 = 5.421e-20
}
```

This is the program that was run. `cargo run --release` prints
0.000975609756097561, 0.9990243902439024, 1000000000000000065,
-1.0842021724855044e-19, NaN, -1.0842021724855044e-19 and inf.
`cargo run` (debug) prints the first three lines and then panics: "attempt
to add with overflow" at `src/distribution/discrete_uniform.rs:288`
(`pmf`; with min = i64::MIN, max = 0 it is "attempt to subtract with
overflow").

## Expected

| a | b | k or q | Method | Crate (debug) | Crate (release) | mpmath (true value) | SciPy |
|---|---|---|---|---|---|---|---|
| 1e18 | 1e18 + 1024 | k = 1e18 + 1 | `cdf` | 0.000975609756097561 | same | 0.001951219512195122 | (not on the grid) |
| 1e18 | 1e18 + 1024 | k = 1e18 + 1 | `sf` | 0.9990243902439024 | same | 0.9980487804878049 | (not on the grid) |
| 1e18 | 1e18 + 1024 | q = 0.001 | `inverse_cdf` | 1e18 + 65 | same | 1e18 + 1 | 1e18 (as a double) |
| -2^63 | -1 | k = -2^62 | `pmf` | panic | -1.0842e-19 | 1.0842021724855044e-19 | 0.0 |
| -2^63 | -1 | k = -2^62 | `ln_pmf` | panic | NaN | -43.66827237527655 | NaN |
| -2^63 | 2^63 - 1024 | k = 0 | `pmf` | panic | -0.0009775171065493646 (-1/1023) | 5.421010862427522e-20 | 0.0 |

Second opinion: SciPy (`scipy.stats.randint`) is wrong at the wide
supports too (its int64 arithmetic overflows there: `pmf` 0, `logpmf` NaN,
`cdf` and `sf` 0 or 1); in all it fails 49 `pmf`, 49 `logpmf`, 41 `cdf`,
38 `sf` and 16 `ppf` points (most `ppf` ones at q = 0, where it returns
a - 1 by its own convention). So the second route is exact rational
arithmetic: `reference/tests/test_functions.py` checks
every `pmf`, `cdf` and `sf` grid value against Python fractions from the
definition (pmf = 1/n, F(k) = (k - a + 1)/n, S(k) = (b - k)/n,
n = b - a + 1), `ln_pmf` against -(e ln 2 + log(n / 2^e)) with e the bit
length of n, and every quantile against exact fractions. For the off-grid
rows: F(1e18 + 1) counts the 2 points 1e18 and 1e18 + 1 of 1025, so it is
2/1025; the quantile at q = 0.001 is the smallest k with
(k - 1e18 + 1)/1025 >= 0.001, k - 1e18 + 1 = ceil(1.025) = 2.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits to
   agree (every value is an exact fraction rounded once); the routes are
   tested against exact fractions at every grid point, the cdf against the
   running sum of the pmf on every support with at most 2001 points, and
   `ln_pmf` against an independent logarithm (`reference/tests/test_functions.py`).
3. **Second opinion**: see "Expected".
4. **Off-grid**: 2,000 random points (Python `random.Random(20261224)`):
   a = +-floor(10^u) with u uniform in [0, 18.96] and the sign at random,
   b = a + floor(10^v) with v uniform in [0, 19.27] (at most i64::MAX), k
   uniform in the support for half of them, within 9 of an end for a
   quarter and up to 1e9 outside the support for the rest (any whole
   number, not only doubles); each run through `pmf`, `ln_pmf`, `cdf` and
   `sf` in a debug and a release build (a copy of the program above that
   reads points), reference from the dataset's routes at 50 digits,
   tolerance 1e-13.
   - `pmf` and `ln_pmf`: all 12 points in the support of the 13 with
     b - a >= 2^63 - 1 panic in debug and give a negative `pmf` and NaN
     `ln_pmf` in release; no other point fails.
   - `cdf` fails at 190 and `sf` at 235 points, all among the 650 with
     |a|, |b| or |k| at least 2^53; none with every value below 2^53
     fails. Worst: `cdf` 1.0 where 0.0244 is right at
     (a, b, k) = (-735745203275980928, -735745203275980888, a), 40 times
     too large; `sf` 2.97e-14 where 1.74e-16 is right at
     (6849138659432994816, 6883670956673772036, b - 6), 170 times.
   - A copy (scratch, not committed) that forms the counts in `i128`
     before converting to `f64` passes all 8,000 evaluations.

   And 1,000 random quantiles (`random.Random(20261225)`), the same supports,
   q uniform in (0, 1) for a third, 10^v with v uniform in [-323.3, -1] for
   a third and 1 - 10^v with v uniform in [-15.9, -1] for the rest, none
   within the 1e-9 margin): 65 of the 109 failures give the true quantile
   when statrs's own search runs on a correctly rounded cdf, so they are
   this finding (all with a value at least 9.2e15 in size; off by -185 to
   237). The other 44 are finding 066.
5. **Root cause** (from the source, `src/distribution/discrete_uniform.rs`):
   - `pmf` returns `1.0 / (self.max - self.min + 1) as f64` and `ln_pmf`
     `-((self.max - self.min + 1) as f64).ln()`, with the subtraction and
     the `+ 1` in `i64`. For a support of more than i64::MAX points it
     overflows: a panic where overflow checks are on, otherwise a wrapped
     negative count (-2^63 + 1 for (i64::MIN, 0), -1023 for
     (i64::MIN, 2^63 - 1024)) or 0 for (i64::MIN, i64::MAX), giving a
     negative probability, NaN or inf.
   - `cdf` returns `(x as f64 - lower + 1.0) / (upper - lower + 1.0)` with
     `lower = self.min as f64`, `upper = self.max as f64`, and `sf`
     `(upper - x as f64) / (upper - lower + 1.0)`: each value is rounded to
     a double before the subtraction, so beyond 2^53 the count k - a + 1 (or
     b - k) is off by up to the spacing of doubles there. At
     (1e18, 1e18 + 1024), k = 1e18 + 1 rounds to 1e18, so the cdf counts 1
     point instead of 2.
   - The default `inverse_cdf` bisects on that `cdf`, so its answer moves
     with the same rounding: 16 of the 25 grid levels at
     (1e18, 1e18 + 1024) are off by 13 to 64 counts; 12 of them are hidden
     on the grid because the quantile is compared as a double, whose
     spacing there is 128 (as the dataset's tolerance reason says), and 4
     show.

   Forming the counts in `i128` (or `u64` for n) before the conversion
   removes both problems (the scratch copy above).

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The size of the support and the distances from its ends are formed with `abs_diff`, exactly, before they are rounded to a double. No signature changes.

- **On the data:** all 45 `pmf` and 45 `ln_pmf` points and the 14 quantiles that part 5 left pass; `ln_pmf` is exact and `pmf`, `cdf` and `sf` are within 2.2e-16.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it), with ends that are no doubles: none of 32,000 values each of `pmf`, `ln_pmf`, `cdf` and `sf` and 24,400 quantiles is beyond the limits, worst 3e-16; the release misses them at 232, 232, 3,173, 3,686 and 2,304.
- **Speed:** the same (0.7 to 1.3 ns).
- **Not changed:** `mean`, `median`, `mode` and `variance` still overflow for ends near the limits of `i64` (see "Notes"); no dataset holds them.

## Notes

A support of more than 2^63 points, or values beyond 2^53, is unusual, but
nothing in the type or the documentation rules it out: `new(min, max)`
accepts any `min <= max` in `i64`, and a release build returns a negative
probability without a sign of trouble. `mean` and `median` compute
`(self.min + self.max) as f64 / 2.0` in `i64` too, which overflows when
min + max leaves i64 (for example (2^62, 2^62 + 4096)); they are not
checked here (the owner skipped `median` and `entropy` for now, and `mean`
and `variance` are closed forms), so this is a lead, not a verified result.
The `cdf` and `sf` failures cannot appear on the grid while the data format
holds inputs as doubles (every grid k is a double, and differences of
doubles of similar size are exact); they are confirmed off the grid.

Since Milestone 7, part 77 (2026-12-13), the default discrete
`inverse_cdf` in `crates/statrs-fix` (patch 0005, finding 066, section
"Fix") no longer overflows beyond 2^62, so 10 `randint_ppf` points with
supports (2^62, 2^62 + 4096) and (-2^62 - 4096, -2^62), q = 0.001 to
0.6) that were finding 066's now reach statrs's `cdf` and fail through
this finding: the cdf rounds k - min to a double. With the 4 points of
this finding at 1e18 that makes 14 (list `RANDINT_PPF` in
`crates/check-statrs-fix/src/expected.rs`). Part 127 clears them
(section "Fix").
