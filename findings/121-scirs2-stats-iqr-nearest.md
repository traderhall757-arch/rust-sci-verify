# 121: scirs2-stats iqr with "nearest" rounds ties away from zero, not to even as NumPy does

- **Crate / version:** scirs2-stats 0.6.6 (`iqr` with interpolation `Some("nearest")`, and `iqr_simd`)
- **Severity:** high (silently wrong: another order statistic, so another range, 5 instead of 6 for (1, 2, 7)); corrected from medium, because the severity rule counts a wrong number without an error as high
- **Status:** approved (Claude, checklist complete, 2026-12-24); draft since part 63d
- **Affected inputs:** the "nearest" method whenever a quartile index is exactly k + 1/2, which happens for every sample size n = 3 (mod 4): one size in four. Other n and, in `iqr`, the other methods agree with NumPy
  (but see findings 207 and 208).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
fn main() {
    // n = 7: 25th percentile index 1.5, 75th index 4.5. NumPy/SciPy "nearest" rounds half
    // to even (indices 2 and 4): IQR = 5 - 3 = 2.
    let x = array![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
    println!("n=7 nearest: {:?}", scirs2_stats::iqr(&x.view(), Some("nearest")).unwrap());
    // n = 3: indices 0.5 and 1.5 -> 0 and 2 in NumPy: IQR = 7 - 1 = 6.
    let mut y = array![1.0, 2.0, 7.0];
    println!("n=3 nearest: {:?}", scirs2_stats::iqr(&y.view(), Some("nearest")).unwrap());
    println!("n=3 nearest, iqr_simd: {:?}", scirs2_stats::iqr_simd(&mut y.view_mut(), 1.5, "nearest", false).unwrap());
}
```

Output:

```text
n=7 nearest: 3.0
n=3 nearest: 5.0
n=3 nearest, iqr_simd: 5.0
```

## Expected

| Sample | Crate | mpmath (exact order statistics) | SciPy 1.18.1 |
|---|---|---|---|
| 1, ..., 7 | 3.0 | 2.0 | 2.0 |
| 1, 2, 7 | 5.0 | 6.0 | 6.0 |

n = 7: the quartile indices are 1.5 and 4.5; NumPy's `percentile(method="nearest")`, which SciPy's `iqr(x, interpolation="nearest")` uses, rounds half to even, giving indices 2 and 4 and
IQR 5 - 3 = 2. n = 3: indices 0.5 and 1.5 round to 0 and 2, so IQR = 7 - 1 = 6.

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). `iqr` and `iqr_simd` take the interpolation from one place, `Interpolation`, where a tie
goes to the neighbour with the even index. Fixed in full: checked as `scirs2_stats_fix::iqr` and `iqr_simd` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 120 points of `iqr` pass in both (6 failed through this cause), worst 6.9e-16 (tolerance 1e-13).

Off-grid (scratch scan, seed 13041): 600 samples with all five methods: `iqr` of the release is wrong at 27, the fix at none.

## Notes

- Both neighbours of k + 1/2 are equally near, so this is a rule for ties and not arithmetic. The crate's documentation does not say which rule it uses; it offers SciPy's five method names and calls itself a "drop-in replacement for `scipy.stats`",
  so SciPy's rule is the one it is held to. Someone who only needs a fixed, sensible rule loses nothing.
- Root cause: `src/dispersion.rs:382` uses `index.round()`, which rounds half away from zero, and `src/quantile_simd.rs:215` takes the upper value for `fraction >= 0.5`.
- Checklist step 2 (part 101): `_mp_iqr` in `reference/rsv_reference/functions.py` (exact order statistics and weights in fractions), tested in
  `reference/tests/test_functions.py` against the standard library's inclusive quartiles, definitions by counting the values below and by comparing every
  index's distance, SciPy's documented example, and a plain double evaluation from differences that stays inside the tolerance at every offset and scale.
- On `iqr` 6 points fail, in both functions: n = 3, 7 and 11, the 7 whole numbers with ties and the two scaled n = 7 samples (at the other sizes 3 (mod 4) the values around the quartiles give the same range). List `IQR_NEAREST` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10101, 2,000 normal samples of 1 to 200 values: all 493 with n = 3 (mod 4) are wrong, by 1.9% in the median and up to 290%, and none of the other 1,507. The scan of part 63d (numpy `default_rng(65)`) gave 512 of 512.
- Gap-map row `scipy.stats.iqr`.
- Nothing was sent to the crate's authors.
