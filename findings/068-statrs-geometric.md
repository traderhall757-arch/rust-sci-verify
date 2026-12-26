# 068: statrs Geometric pmf wraps the count to 32 bits, pmf and ln_pmf lose digits for small p, and inverse_cdf returns 0 at tiny q

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Geometric`,
  methods `pmf` and `ln_pmf` of `Discrete`, and `inverse_cdf` of
  `DiscreteCDF`)
- **Severity:** high (silently wrong answers: `pmf(0.5, 2^32) = 1` and
  `pmf(0.5, 2^31 + 1) = inf` where the true value is 0; a panic in debug
  builds at k = 2^31; `ln_pmf` up to 20% off at p = 1e-17; `pmf` 5.1e-10 off
  at p = 1e-5, k = 1e7; `inverse_cdf` returns 0, below the support)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 128 of the 436 points of
  `reference/data/geom_pmf.jsonl` (tolerance 2e-13), 59 of the 436 points of
  `reference/data/geom_logpmf.jsonl` (tolerance 1e-13) and 3 of the 311
  points of `reference/data/geom_ppf.jsonl` (tolerance 0). The exact lists
  are `GEOM_PMF`, `GEOM_LOGPMF` and `GEOM_PPF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Three causes
  (section "Confirmation checklist", step 5):
  1. **`pmf` converts the count to a 32-bit integer.** 101 of the 128 `pmf`
     points have k >= 2^31 (every p on the grid). The exponent k - 1 wraps
     modulo 2^32, so the result is the pmf at an unrelated count: 1.0 at
     p = 0.5, k = 2^32 (the wrapped exponent is -1, giving p / (1 - p)),
     inf at k = 2^31 + 1 and at k = 1e18, 1 at p = 1, k = 2^32 + 1, and
     1e-10 instead of 6.5e-11 at p = 1e-10, k = 2^32 + 1. At k = 2^31 exactly
     the subtraction overflows: 16 points **panic** in debug builds
     ("attempt to subtract with overflow"); a release build returns the pmf
     at 2^31 - 1 there instead.
  2. **1 - p is rounded, then raised to a large power.** The other 27 `pmf`
     points (k < 2^31, p = 1e-20, 1e-17, 1e-10, 1e-5, 0.001 and 0.01) and all
     59 `ln_pmf` points (p <= 1e-5) come from forming 1 - p in doubles: its
     rounding error, up to 1.1e-16 relative, is multiplied by k - 1. On the
     grid `ln_pmf` is up to 0.20 off at p = 1e-17, 2.2e-4 at p = 1e-20
     (where 1 - p is exactly 1), 8.3e-8 at p = 1e-10 and 4.6e-12 at
     p = 1e-5. `pmf` also uses `powi`, repeated multiplication, which adds a
     rounding error per squaring: 8.0e-13 off at p = 0.001, k = 1e5.
  3. **`inverse_cdf` can return 0, which is not in the support.** For q
     below about 1e-323 and p above about 0.86, the ratio
     log1p(-q) / log1p(-p) underflows to 0 and its ceiling 0 is returned. The
     support starts at 1 and cdf(0) = 0 < q, so the answer is 1. On the grid
     this is q = 5e-324 at p = 0.9, 0.99 and 1 - 1e-10.

`cdf` and `sf` pass every point (they use `ln_1p(-p)`). `inverse_cdf` at
q = 1 (`u64::MAX` where the true answer is +inf) is finding 069, which also
covers Poisson.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, DiscreteCDF, Geometric};
use std::hint::black_box;

fn main() {
    // black_box keeps the compiler from evaluating powi itself in release builds.
    let g = |p: f64| Geometric::new(black_box(p)).unwrap();
    println!("{:?}", g(0.5).pmf(4_294_967_296)); // should be 0.0
    println!("{:?}", g(0.5).pmf(2_147_483_649)); // should be 0.0
    println!("{:?}", g(1e-10).pmf(4_294_967_297)); // should be 6.508365590762948e-11
    println!("{:?}", g(1e-5).pmf(10_000_000)); // should be 3.718253573106384e-49
    println!("{:?}", g(0.001).pmf(100_000)); // should be 3.5420697581015364e-47
    println!("{:?}", g(1e-17).ln_pmf(100_000_000_000_000_000)); // should be -40.14394658089878
    println!("{:?}", g(1e-5).ln_pmf(1_000_000)); // should be -21.512965465253565
    println!("{:?}", g(0.9).inverse_cdf(5e-324)); // should be 1
    println!("{:?}", g(0.5).pmf(2_147_483_648)); // should be 0.0; panics in debug builds
}
```

This is the program that was run. Debug and release builds print the same
first eight lines (the "Crate" column below); on the last line a debug build
panics with "attempt to subtract with overflow" at `geometric.rs:330` and a
release build prints 0.0. Without `black_box` a release build can fold
`powi` at compile time and print other values for the `powi` rows.

## Expected

| p | k or q | Method | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|
| 0.5 | 2^32 | `pmf` | 1.0 | 0.0 | 0.0 | huge |
| 0.5 | 2^31 + 1 | `pmf` | inf | 0.0 | 0.0 | inf |
| 1e-10 | 2^32 + 1 | `pmf` | 1e-10 | 6.508365590762948e-11 | 6.508365359476994e-11 | 0.54 |
| 1e-5 | 1e7 | `pmf` | 3.718253574998687e-49 | 3.718253573106384e-49 | 3.7182535747986184e-49 | 5.1e-10 |
| 0.001 | 1e5 | `pmf` | 3.542069758104386e-47 | 3.5420697581015364e-47 | 3.542069758101229e-47 | 8.0e-13 |
| 1e-17 | 1e17 | `ln_pmf` | -39.14394658089878 | -40.14394658089878 | -40.14394658089878 | 0.025 |
| 1e-5 | 1e6 | `ln_pmf` | -21.512965465208055 | -21.512965465253565 | -21.512965465253565 | 2.1e-12 |
| 0.9 | q = 5e-324 | `inverse_cdf` | 0 | 1 | 0 | 1 |
| 0.5 | 2^31 | `pmf` | panic (debug) | 0.0 | 0.0 | |

The mpmath values are the dataset's routes at 50 digits; at 100 digits they
round to the same doubles.

Second opinion: SciPy (`scipy.stats.geom`) agrees with mpmath at the
`ln_pmf` rows and the large-k rows, and passes every `geom_logpmf`,
`geom_cdf` and `geom_sf` point. Its `pmf` is not a second opinion for small
p: it fails 56 `geom_pmf` points itself (p <= 0.01, the same rounded 1 - p),
including the p = 1e-10 and 1e-5 rows. Its `ppf` returns 0 at q = 5e-324
too. So for those rows the second routes are mpmath ones, tested against the
dataset's route in `reference/tests/test_functions.py`: the product formula
p (1 - p)^(k - 1) with 1 - p formed exactly (at 400 digits), the binomial
series of log(1 - p), and the pmf as the difference of two tails. By hand:
(k - 1) ln(1 - p) = -(k - 1)(p + p^2 / 2 + ...) is -1.0000000000000000005
at p = 1e-17, k = 1e17, so ln_pmf = ln(1e-17) - 1.0... = -40.14394658089878
(statrs gets -39.14 because 1 - 1e-17 rounds to 1 - 1.1e-16 and the log
then is -1.1e-16, times k); and at p = 0.9, q = 5e-324 the cdf at 1 is
p = 0.9 >= q, so the smallest k with cdf(k) >= q is 1.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits to
   round to the same double (no `geom_*` point is unstable). The routes take
   log(1 - p) as `log1p(-p)` with log2(1 / p) extra bits, so 1 - p is
   never rounded; they are tested against the product formula, the binomial
   series and the difference of tails, and the quantile route (the closed
   form ceil(log1p(-q) / log1p(-p)), bracketed by the tail routes) against
   the product formula's cdf at k and k - 1, in
   `reference/tests/test_functions.py`.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 4,000 random points for `pmf` and `ln_pmf` (Python
   `random.Random(20261215)`): p = 10^u with u uniform in [-20, 0] for 80%
   of them and p = 1 - 10^w with w uniform in [-12, -0.3] for the rest;
   k = floor(10^v) with v uniform in [0, 18]; references by the dataset's
   routes at 50 digits. `pmf` fails 2,257: 1,504 with k >= 2^31 (the
   smallest failing such k is 2.153e9, every p) and 753 with k < 2^31 (worst
   1.06e-7 at p = 5.31e-13, k = 2.111e9). `ln_pmf` fails 1,843, all with
   p <= 4.66e-4. 1,000 random quantile points (`random.Random(20261216)`):
   p uniform in (0.5, 1), q = 5e-324 times a random integer 1 to 16 for half
   and 10^u with u uniform in [-323, -300] for the rest; 12 fail, every one
   returning 0. Scratch copies of the three methods (not committed) with
   `pmf = p * ((k - 1) as f64 * (-p).ln_1p()).exp()`,
   `ln_pmf = (k - 1) as f64 * (-p).ln_1p() + p.ln()` and the quantile
   clamped to at least 1 pass all 5,000 points and every grid point.
5. **Root cause** (from the source, `src/distribution/geometric.rs`):
   - **Cause 1:** `pmf` is `(1.0 - self.p).powi(x as i32 - 1) * self.p`.
     `x as i32` keeps the low 32 bits of the u64 count, so every k >= 2^31
     is evaluated at a wrong exponent, and at k = 2^31 (`i32::MIN`) the
     `- 1` overflows, which panics when overflow checks are on (debug
     builds, and `cargo test`).
   - **Cause 2:** `pmf` forms `1.0 - self.p` and `ln_pmf` is
     `(x - 1) as f64 * (1.0 - self.p).ln() + self.p.ln()`. The relative
     rounding error of 1 - p becomes an absolute error of (k - 1) times it
     in the log, all of (k - 1) p when p < 1.1e-16 (1 - p is then exactly
     1). `powi` adds one rounding per squaring on top. `ln_1p(-p)`, which
     `cdf` and `sf` already use, avoids both.
   - **Cause 3:** `inverse_cdf` is
     `((-x).ln_1p() / (-self.p).ln_1p()).ceil() as u64` for 0 < x < 1. When
     -ln(1 - p) > 1, the quotient of a subnormal q by it can round to 0,
     and the ceiling of 0 is 0. A `max(1)` restores the support's first
     point.

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Cause 1: the count stays a 64-bit number. Cause 2: up to 64 trials the power of 1 - p is formed by squaring in two doubles, with the rounding error of 1 - p; beyond that it is exp((x - 1) ln_1p(-p)) with the rounding error of the product. Cause 3: the quantile is at least 1. No signature changes.

- **On the data:** all 128 `pmf`, 59 `ln_pmf` and 3 `inverse_cdf` points pass, worst 4.6e-14 and 2.2e-16. The 15 quantiles at q = 1 are finding [069](069-statrs-discrete-inverse-cdf-at-one.md).
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it): none of 32,000 `pmf`, 32,000 `ln_pmf` and 29,471 quantiles is beyond the limits, worst 6.1e-14 and 3.3e-16; the release misses them at 19,797, 17,346 and 1,147.
- **`inverse_cdf` still panics** where the quantile exceeds 2^64, as documented; the new `try_inverse_cdf` returns an error there (finding 069, "Fix").
- **Speed:** `pmf` 17 to 41 ns instead of 3 to 16, `ln_pmf` 11 instead of 1.3.

## Notes

The geometric distribution counts trials up to the first success, so
`pmf` and `ln_pmf` at small p and large k are the likelihood of a rare event
seen late, for example in reliability and waiting-time fits; the error grows
with k p, so it matters exactly when the counts are of order 1 / p or more.
Cause 1 needs k >= 2^31 (about 2.1e9), which a waiting-time model with
p near 1e-9 reaches routinely; there `pmf` can return 1 or inf, which no
probability can be. Cause 3 needs q below about 1e-323, so it matters
mainly to code that maps very small probabilities (for example from
log-space computations) to counts. Not counted here: `inverse_cdf` panics
when the quantile exceeds `u64::MAX` (documented); the grid does not reach
it. Grid quantile points at tiny p near q = 1/2 are left out by the
dataset's step margin (its grid description says why).
