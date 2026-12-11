# 089: statrs ranks does not tie repeated infinities and panics on NaN

- **Crate / version:** statrs 0.19.1 (`Data::ranks(RankTieBreaker)`, SciPy's `rankdata`)
- **Severity:** high (silently wrong ranks for any input with a repeated +inf or -inf; a
  panic for NaN)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** repeated +inf or -inf with the Average, Min or Max tie breakers
  (Ordinal and First are fine); any NaN panics. Finite input is ranked correctly.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::statistics::{Data, OrderStatistics, RankTieBreaker};
fn main() {
    let v = [f64::INFINITY, 1.0, f64::INFINITY, f64::NEG_INFINITY, 2.0, f64::NEG_INFINITY];
    for tb in [RankTieBreaker::Average, RankTieBreaker::Min, RankTieBreaker::Max] {
        println!("{:?}: {:?}", tb, Data::new(v).ranks(tb));
    }
    println!("{:?}", Data::new([1.0, f64::NAN, 0.5]).ranks(RankTieBreaker::Average)); // panics
}
```

## Expected

Input [inf, 1, inf, -inf, 2, -inf]:

| Tie breaker | Crate | Correct (SciPy `rankdata`, exact) |
|---|---|---|
| Average | [5, 3, 6, 1, 4, 2] | [5.5, 3, 5.5, 1.5, 4, 1.5] |
| Min | [5, 3, 6, 1, 4, 2] | [5, 3, 5, 1, 4, 1] |
| Max | [5, 3, 6, 1, 4, 2] | [6, 3, 6, 2, 4, 2] |

Ranks are exact integers or halves, so the reference is exact; mpmath is not needed (step 2
is about committing a dataset with this case, which waits).

## Notes

- Root cause: `src/statistics/slice_statistics.rs:183` tests ties with
  `(*elt - prev_elt).abs() <= 0.0`; inf - inf is NaN, so equal infinities never tie.
  `:166` sorts with `partial_cmp(..).unwrap()`, which panics on NaN (SciPy returns NaN ranks
  by default).
- Off-grid (scratch scan, seed 6303): 200 arrays of length 5 to 40 mixing integers, +inf and
  -inf: 173 wrong for Average, Min and Max; Ordinal always right.
- Gap-map row `scipy.stats.rankdata`.
