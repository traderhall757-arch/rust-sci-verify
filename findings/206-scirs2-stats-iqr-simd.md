# 206: scirs2-stats iqr_simd, quantile_simd and median_simd pick the wrong values

- **Crate / version:** scirs2-stats 0.6.6 (`iqr_simd`; also `quantile_simd`, `median_simd`, `percentile_simd` and `quickselect_simd`, which share the code, and `quantiles_simd`, `mad_simd`, `percentile_range_simd` and `gini_simd`; without default features)
- **Severity:** high (silently wrong on ordinary data: the median of 1 to 9 is given as 7, and a range can be negative)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** any unsorted sample of 3 values or more (`iqr_simd`: 92% of samples of 13 to 200 values, every method). `iqr`, which sorts, picks the right values.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::{iqr, iqr_simd, median_simd, quantile_simd};
fn main() {
    // 1 to 9, mixed: the quartiles are 3 and 7, the median 5.
    let x = array![5.0, 9.0, 1.0, 7.0, 3.0, 8.0, 2.0, 6.0, 4.0];
    let copy = || -> Array1<f64> { x.clone() };
    println!("iqr            = {:?}", iqr(&x.view(), Some("linear")).unwrap());
    println!("iqr_simd       = {:?}", iqr_simd(&mut copy().view_mut(), 1.5, "linear", false).unwrap());
    for q in [0.25, 0.5, 0.75] {
        println!("quantile_simd({q}) = {:?}", quantile_simd(&mut copy().view_mut(), q, "linear").unwrap());
    }
    println!("median_simd    = {:?}", median_simd(&mut copy().view_mut()).unwrap());
    // The first 9 values of the dataset's pattern: a negative range.
    let mut y = array![-0.5, 0.419, 0.338, 0.257, 0.176, 0.095, 0.014, -0.067, -0.148];
    println!("iqr = {:?}, iqr_simd = {:?}", iqr(&y.view(), None).unwrap(), iqr_simd(&mut y.view_mut(), 1.5, "linear", false).unwrap());
}
```

Output:

```text
iqr            = 4.0
iqr_simd       = 6.0
quantile_simd(0.25) = 1.0
quantile_simd(0.5) = 7.0
quantile_simd(0.75) = 6.0
median_simd    = 7.0
iqr = 0.324, iqr_simd = -0.08100000000000002
```

## Expected

| Sample | Quantity | Crate | mpmath (exact order statistics) | SciPy 1.18.1 |
|---|---|---|---|---|
| 1 to 9, mixed | IQR | 6.0 | 4.0 | 4.0 |
| 1 to 9, mixed | median | 7.0 | 5.0 | 5.0 |
| the dataset's n = 9 sample | IQR | -0.08100000000000002 | 0.324 | 0.324 |

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). One `partition` that puts the pivot in its place serves the selection
and the sort. Fixed in full: checked as `scirs2_stats_fix::iqr_simd`, `quantile_simd` and `quickselect_simd` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 120 points of `iqr` (39 failed) and all 24 of `iqr_offset` (14 failed) pass, worst 6.9e-16 (tolerance 1e-13).

Off-grid (scratch scan, seed 13041): about 600 samples each. The release is wrong at 303 for `iqr_simd`, 170 for `quantile_simd`, 171 for `quantiles_simd`, 314 of 494 for `mad_simd` and 60 of 238 for `gini_simd`; the fix at none. The patched functions take 0.5 to 1.1 times as long.

## Notes

- Root cause: `partition_simd` (`src/quantile_simd.rs:44`) returns the index where its two pointers meet, and `quickselect_simd` (line 15) takes that index for the final place of the pivot. Nothing puts the pivot there, so the value at that index may belong elsewhere and
  the search stops at it or goes on in the wrong half.
- Confirmed with a port of the two functions: it gives the crate's value at all 1,500 random samples (seed 10108, 2 to 60 values, of which the crate gets 1,174 wrong), and with a partition that puts the pivot in its place all 1,500 are right.
- Checklist step 2 (part 101): `_mp_iqr` in `reference/rsv_reference/functions.py` (exact order statistics and weights in fractions), tested in
  `reference/tests/test_functions.py` against the standard library's inclusive quartiles, definitions by counting the values below and by comparing every
  index's distance, SciPy's documented example, and a plain double evaluation from differences that stays inside the tolerance at every offset and scale.
- On `iqr` 32 of the 120 points fail through this (`IQR_SIMD`: samples of 9 to 100 values, every method) and on `iqr_offset` 4 of 24 (`IQR_SIMD_OFFSET`), lists in `crates/check-scirs2-stats/src/expected.rs`. `iqr_simd` has the faults of findings 121, 207 and 208 as well.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10101, 2,000 normal samples of 1 to 200 values with each of the five methods: `iqr_simd` is wrong at 8,877 of 10,000 and negative at 43; it is right for 1 and 2 values and wrong at 14 of 45 with 3 values (8 of them through finding 121), 8 of 60 with 4, 21 of 53 with 5, and 8,637 of 9,405 with 13 or more.
  `iqr` is wrong only through finding 121.
- Corrected in part 130: `quantiles_simd` with several levels sorts first, but its sort (`introsort_simd`) trusts the same `partition_simd` and leaves samples unsorted: wrong at 171 of 600 random samples. `gini_simd`, which sorts with it, is wrong at 60 of 238, and `mad_simd` (which calls `median_simd`) at 314 of 494 (seed 13041). `percentile_range_simd` calls `quantile_simd`. This finding said until then that `quantiles_simd` was not affected; it had not been run.
- Gap-map row `scipy.stats.iqr`, where `iqr` is the matched function.
- Nothing was sent to the crate's authors.
