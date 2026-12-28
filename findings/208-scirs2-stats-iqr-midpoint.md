# 208: scirs2-stats iqr with "midpoint" overflows for values above 9e307

- **Crate / version:** scirs2-stats 0.6.6 (`iqr` and `iqr_simd` with "midpoint"; without default features)
- **Severity:** medium (silently wrong: infinity where the range is 1.45e308; NaN where both quartiles overflow). Only for values above about 9e307
  Was high until part 124 (2026-12-26): values above 9e307 are needed. 5,000 samples of sizes from 1e-149 to 1e150 (part 124) are right (rule in [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** "midpoint" when the two values around a quartile add up to more than the largest double, 1.8e308. "linear" and the other methods are right there.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::iqr;
fn main() {
    let x = array![1e308, 1.2e308, 1.5e308, 1.7e308];
    let y = array![1e307, 2e307, 1.5e308, 1.7e308];
    for m in ["linear", "midpoint"] {
        println!("{m}: {:?} {:?}", iqr(&x.view(), Some(m)).unwrap(), iqr(&y.view(), Some(m)).unwrap());
    }
}
```

Output:

```text
linear: 4.0000000000000024e307 1.375e308
midpoint: NaN inf
```

## Expected

| Sample | Crate | mpmath (exact) | SciPy 1.18.1 |
|---|---|---|---|
| (1, 1.2, 1.5, 1.7) 1e308 | NaN | 5e307 | NaN (also wrong) |
| (0.1, 0.2, 1.5, 1.7) 1e308 | inf | 1.45e308 | inf (also wrong) |

By hand: (1.5 + 1.7) / 2 - (1 + 1.2) / 2 = 0.5 and (1.5 + 1.7) / 2 - (0.1 + 0.2) / 2 = 1.45. The second route is the plain double evaluation of the dataset's tests.

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). The midpoint is the interpolation with the weight 1/2, which does not
overflow. Fixed in full: checked as `scirs2_stats_fix::iqr` and `iqr_simd` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), the point of `iqr` that failed in each passes.

## Notes

- Root cause: `src/dispersion.rs:395` and `src/quantile_simd.rs:212` compute (a + b) / 2, whose sum overflows; a + (b - a) / 2 does not here. Two infinite quartiles give inf - inf = NaN.
- Checklist step 2 (part 101): `_mp_iqr` in `reference/rsv_reference/functions.py` (exact order statistics and weights in fractions), tested in
  `reference/tests/test_functions.py` against the standard library's inclusive quartiles, definitions by counting the values below and by comparing every
  index's distance, SciPy's documented example, and a plain double evaluation from differences that stays inside the tolerance at every offset and scale.
- On `iqr` 1 point fails in each function (`IQR_MIDPOINT` in `crates/check-scirs2-stats/src/expected.rs`), and in SciPy. At the points whose true range is above the largest double (tagged overflow) NaN and infinity are accepted.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10104, 300 samples of 2 to 30 values uniform in (0.3, 1.79) 1e308: `iqr` with "midpoint" gives infinity at 238 and NaN at 55; "linear" is right at all 300.
- Gap-map row `scipy.stats.iqr`.
- Nothing was sent to the crate's authors.
