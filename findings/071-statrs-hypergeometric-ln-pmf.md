# 071: statrs Hypergeometric ln_pmf panics in a debug build when k is above the number of draws

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Hypergeometric`,
  method `ln_pmf` of `Discrete`)
- **Severity:** medium (a crash, "attempt to subtract with overflow", for
  every k above the number of draws n, but only where integer overflow
  checks are on, as in a debug build or a test; a release build returns
  the right answer, -inf)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 25 of the 80 points of
  `reference/data/hypergeom_logpmf.jsonl` that are tagged pole (the log of
  a zero probability, where -inf is the answer): every point with
  k = n + 1, one for each (N, K, n) of the grid. The other 55 pole points
  (k below the support, or above K but not above n) give -inf and pass.
  The exact list is `HYPERGEOM_LOGPMF_PANIC` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). The test suite
  runs in a debug build, so it sees the panic.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, Hypergeometric};

fn main() {
    let h = Hypergeometric::new(10, 5, 3).unwrap();
    println!("{:?}", h.pmf(4)); // 0.0: 4 successes in 3 draws is impossible
    println!("{:?}", h.ln_pmf(2)); // log(5 / 12), about -0.8755
    println!("{:?}", h.ln_pmf(4)); // should be -inf (log 0); panics in a debug build
}
```

This is the program that was run. `cargo run --release` prints 0.0,
-0.8754687373539012 and -inf; `cargo run` (debug) prints the first two
lines and then panics: "attempt to subtract with overflow" at
`src/distribution/hypergeometric.rs:419`.

## Expected

| N | K | n | k | Method | Crate (debug) | Crate (release) | mpmath (true value) | SciPy |
|---|---|---|---|---|---|---|---|---|
| 10 | 5 | 3 | 4 | `ln_pmf` | panic | -inf | -inf (pole) | -inf |
| 10 | 5 | 3 | 4 | `pmf` | 0.0 | 0.0 | 0.0 | 0.0 |

Second opinion: SciPy (`scipy.stats.hypergeom.logpmf`) returns -inf at all
22 of the 25 points it evaluates (it is not called at N = 1e18). By hand:
k successes need k draws, so P(X = k) = 0 and log P(X = k) = -inf for every
k > n; statrs's own `pmf` returns 0 there.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, debug and release mode).
2. **Arbiter checked**: the dataset tags every k outside the support
   max(0, n + K - N)..=min(K, n) as a pole by rule, where the mpmath route
   refuses (`reference/tests/test_functions.py` checks the tags and the
   refusal); the expected answer is -inf.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 1,000 random points (Python `random.Random(20261222)`):
   N = round(10^u) with u uniform in [0, 18], K and n uniform in 0..=N,
   k = n + 1 + round(10^t) (t uniform in [0, 19], below 2^64) for 40% of
   them, uniform in the support for 30% and uniform outside the support
   but at most n for the rest, run through `ln_pmf` in a debug and a
   release build of the program above (extended to read points). All 411
   points with k > n panic in the debug build and give -inf in the
   release build; the 238 points outside the support with k <= n give
   -inf and the 351 in the support a finite value in both builds.
5. **Root cause** (from the source, `src/distribution/hypergeometric.rs`):
   `ln_pmf` is
   `ln_binomial(K, x) + ln_binomial(N - K, n - x) - ln_binomial(N, n)`
   with unsigned 64-bit counts, and `n - x` underflows for x > n. With
   overflow checks on, Rust panics; without them it wraps to a huge
   number, `ln_binomial(N - K, huge)` returns -inf (its guard k > n), and
   the answer happens to be right. `pmf` has the guard `if x > self.draws
   { 0.0 }` before the same subtraction; `ln_pmf` does not. Adding the same
   guard (`f64::NEG_INFINITY`) removes the panic.

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). `ln_pmf` asks first whether x is in the support, and nothing is subtracted before that. `min` had the same fault for counts whose sum exceeds 2^64 and is fixed too. No signature changes.

- **On the data:** all 25 points pass.
- **Off the grid:** none of the 32,000 `ln_pmf` values of finding [052](052-statrs-hypergeometric.md), "Fix", panics; 5% of the random counts were not held to the support.

## Notes

A debug build is the default for `cargo run`, `cargo test` and most
development, so a caller evaluating a log-likelihood over a range of
counts (for example 0..=K, when K > n) crashes there and not in
production, which makes the bug easy to miss and confusing to meet.
`pmf`, `cdf` and `sf` handle k > n without a panic. The accuracy problems
of `ln_pmf` inside the support are finding
[052](052-statrs-hypergeometric.md).
