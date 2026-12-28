# 089: statrs ranks does not tie repeated infinities, panics on NaN, and ranks a single NaN

- **Crate / version:** statrs 0.19.1 (`Data::ranks(RankTieBreaker)`, SciPy's `rankdata`)
- **Severity:** high (silently wrong ranks for any sample with a repeated +inf or -inf; a panic for NaN)
  **Kept high in part 124** (2026-12-26): the rule on extreme numbers ([README.md](README.md), "Severity") speaks of sizes, and infinity is not one (owner, 2026-12-28, question 27 in `docs/status.md`: "Keep both high").
- **Status:** approved (Claude, checklist complete, 2026-12-24). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** repeated +inf or -inf with the Average, Min or Max tie breakers (First is right); any sample with a NaN: a panic, or rank 1
  where the NaN is the only value. Finite samples are ranked correctly with every tie breaker.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::statistics::{Data, OrderStatistics, RankTieBreaker};
fn main() {
    let v = [f64::INFINITY, 1.0, f64::INFINITY, f64::NEG_INFINITY, 2.0, f64::NEG_INFINITY];
    for tb in [RankTieBreaker::Average, RankTieBreaker::Min, RankTieBreaker::Max, RankTieBreaker::First] {
        println!("{:?}: {:?}", tb, Data::new(v).ranks(tb));
    }
    println!("one NaN: {:?}", Data::new([f64::NAN]).ranks(RankTieBreaker::First));
    println!("{:?}", Data::new([1.0, f64::NAN, 0.5]).ranks(RankTieBreaker::Average)); // panics
}
```

Output:

```text
Average: [5.0, 3.0, 6.0, 1.0, 4.0, 2.0]
Min: [5.0, 3.0, 6.0, 1.0, 4.0, 2.0]
Max: [5.0, 3.0, 6.0, 1.0, 4.0, 2.0]
First: [5.0, 3.0, 6.0, 1.0, 4.0, 2.0]
one NaN: [1.0]
thread 'main' panicked at statrs-0.19.1/src/statistics/slice_statistics.rs:166:74:
called `Option::unwrap()` on a `None` value
```

## Expected

Input [inf, 1, inf, -inf, 2, -inf]:

| Tie breaker | Crate | Correct (exact; SciPy `rankdata` agrees) |
|---|---|---|
| Average | [5, 3, 6, 1, 4, 2] | [5.5, 3, 5.5, 1.5, 4, 1.5] |
| Min | [5, 3, 6, 1, 4, 2] | [5, 3, 5, 1, 4, 1] |
| Max | [5, 3, 6, 1, 4, 2] | [6, 3, 6, 2, 4, 2] |
| First | [5, 3, 6, 1, 4, 2] | [5, 3, 6, 1, 4, 2] |

A sample with a NaN has no order, so its ranks are undefined: SciPy returns NaN for every value, and an error would do as well
(`docs/conventions.md`, arrays, shared rule 3). A panic is never accepted, nor is a finite rank.

## Notes

- Root cause: `src/statistics/slice_statistics.rs:183` tests ties with `(*elt - prev_elt).abs() <= 0.0`; inf - inf is NaN, so equal
  infinities never tie (`*elt == prev_elt` would do). `:166` sorts with `partial_cmp(..).unwrap()`, which panics on NaN; a single value is never
  compared, so a lone NaN gets rank 1.
- Checklist step 2 (part 103): ranks are counts of exact comparisons, so the arbiter is exact. `_mp_rankdata` in `reference/rsv_reference/functions.py` counts the values below
  and equal to each value; `reference/tests/test_functions.py` checks it against a second route (sorting and sharing out the tied places), SciPy, the sum n (n + 1) / 2 and this
  sample by hand.
- On `rankdata` 28 of 84 points fail: the average, min and max ranks of the 4 samples with a repeated infinity (`RANKDATA_INFINITY`, 12) and
  every tie breaker on the 4 samples with a NaN (`RANKDATA_NAN`, 16), in `crates/check-statrs/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6): seed 10301 (Python `random.Random`), 3,000 finite samples of 1 to 60 whole numbers, decimals, zeros of both signs, subnormal numbers and
  the largest doubles: right with every tie breaker. 3,000 more with infinities: wrong at exactly the 2,458 with a repeated one, for Average, Min and Max; First always right. Part 63's scan (seed
  6303) had found the same.
- A right version here: `anofox_statistics::rank` 0.10.1 (average ranks only; an error for NaN) passes every point and both scans.
- Gap-map row `scipy.stats.rankdata`. Nothing was sent to the crate's authors.

## Fix

Part 127 (2026-12-26, asked for by the owner), part 15 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Two values tie where they are equal (`*elt == prev_elt`), and a sample with a NaN gets NaN for every rank, as SciPy gives, before it is sorted. No signature changes.

- **On the data:** all 84 points of `rankdata` pass, the 28 that failed too (the 16 with a NaN by a NaN for every value, which is accepted there).
- **Off the grid** (`crates/check-statrs-fix/src/ranks.rs` keeps 200 such samples; the scan of 20,000, xorshift seed 12715, is not committed, rule 6): samples of 1 to 60 whole numbers, decimals, zeros of both signs, subnormal numbers and the largest doubles, half of them with infinities, each with every tie breaker. Every rank equals its definition, the
  count of smaller and equal values; statrs 0.19.1 is wrong at every sample with a repeated infinity, except with `First`. A NaN put anywhere into each sample makes every rank NaN.
- **Finite samples** keep their ranks: identical at all 42,748 pairs of a finite sample and a tie breaker.
- **Speed:** the same to within 3% (112 instead of 109 ns for 10 values, 26 instead of 26 us for 1,000).
