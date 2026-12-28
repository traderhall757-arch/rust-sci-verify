# 319: scirs2-stats rank tests give an ordinary p-value, crash or never return for a sample with a NaN

- **Crate / version:** scirs2-stats 0.6.6 (`spearmanr`, `kendalltau`, `mann_whitney`, `mann_whitney_u`, `wilcoxon`, `wilcoxon_signed_rank`, `kruskal_wallis`, `kruskal_wallis_h`, both `ks_2samp`; also `iqr`, `iqr_simd`, `quantile_simd` and `quantiles_simd`; without default features)
- **Severity:** high (silently wrong: p = 0.0006, 0.19 or 0.87 for the same values in three orders; `nonparametric::ks_2samp` never returns)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** every sample with a value that is not a number, in any place. With at most 20 values the result depends on the place; with more, the standard library's sort can also panic, because no order is consistent.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, ArrayView1};
use scirs2_stats::{kendalltau, kruskal_wallis, mann_whitney, spearmanr, wilcoxon};
fn main() {
    let (x, y) = ([1.2, 3.4, 0.5, 7.7, 2.1, 5.5, 4.0, 9.1], [2.0, 2.9, 1.5, 6.1, 3.3, 4.4, 5.2, 8.0]);
    let y = ArrayView1::from(&y);
    for place in [0, 3, 7] {
        let mut x = x;
        x.swap(0, place); // the same values each time, in another order
        x[place] = f64::NAN;
        let x = ArrayView1::from(&x);
        println!("NaN at {place}: mann_whitney {:?}", mann_whitney(&x, &y, "two-sided", true).unwrap());
        println!("  spearmanr {:?}", spearmanr(&x, &y, "two-sided").unwrap());
        println!("  kendalltau {:?}", kendalltau(&x, &y, "b", "two-sided").unwrap());
        println!("  wilcoxon {:?}", wilcoxon(&x, &y, "wilcox", true).unwrap());
    }
    let mut long: Array1<f64> = (0..25).map(|i| f64::from(i * 7 % 25)).collect();
    long[12] = f64::NAN;
    let other: Array1<f64> = (0..25).map(f64::from).collect();
    let r = std::panic::catch_unwind(|| kruskal_wallis(&[long.view(), other.view()]));
    println!("25 values: panics: {}", r.is_err());
}
```

Output (without the message of the panic):

```text
NaN at 0: mann_whitney (31.0, 0.8748259769492438)
  spearmanr (0.9285714285714286, 0.0008629681828999776)
  kendalltau (0.35714285714285715, 0.2160205809554588)
  wilcoxon (16.0, 0.8336348830246822)
NaN at 3: mann_whitney (20.0, 0.18926296331502535)
  spearmanr (0.8095238095238095, 0.014902667686230019)
  kendalltau (0.07142857142857142, 0.8045709480174357)
  wilcoxon (17.0, 0.9441825132504833)
NaN at 7: mann_whitney (0.0, 0.0006420887958647582)
  spearmanr (0.5952380952380952, 0.11952980613879234)
  kendalltau (0.0, 1.0)
  wilcoxon (11.0, 0.36272650648509813)
25 values: panics: true
```

`nonparametric::ks_2samp` does not return for these samples.

## Expected

| Data | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| NaN at 0, 3, 7, each test | the values above | none exists: NaN, NaN | NaN, NaN |
| 25 values with a NaN, `kruskal_wallis` | panic | none exists: NaN, NaN | NaN, NaN |

NaN is neither less than, equal to nor greater than another value, so it has no rank, and the ranks of the others are not known either. SciPy's default (`nan_policy="propagate"`) gives NaN. So do `pearsonr`, `skew`, `kurtosis`, `levene` and `one_way_anova` of this crate.

## Fix

Milestone 14, part 130 (2026-12-27): [the seventh scirs2-stats patch](../fixes/scirs2-stats/0007-Give-every-correlation-the-same-values-and-NaN-besid.patch), held, not submitted (rule 8). `kruskal_wallis`, `kruskal_wallis_h` and the two `ks_2samp` were mended by the sixth patch, whose shared ranking looks for NaN first; the seventh does the same for the rest. Fixed in full: all 18 points of the
new dataset `rank_tests_nan` pass for the ten tests ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)). `iqr`, `iqr_simd`, `quantile_simd`, `quantiles_simd` and Silverman's bandwidth, which are not tests of two samples, are checked in the crate's own test
`test_no_order_beside_nan`.

## Notes

- Root cause: `partial_cmp(..).unwrap_or(Equal)` as the order of the sort. NaN then equals everything, but its neighbours do not equal each other. `nonparametric::ks_2samp` steps past the smaller of two values and past none when neither is smaller.
- Not mended: `quantile`, `percentile`, `gini_coefficient`, `ks_1samp`, `runs_test`, `anderson_darling` and about 100 more places in the crate that sort in the same way. They have not been compared.
- Checklist step 2: a point with a NaN has no true value by definition; the generator tags it `pole` by the rule `_any_nan`, and `test_no_rank_test_exists_beside_nan` in `reference/tests/test_functions.py` checks that SciPy gives NaN for five of the tests at every point.
- List `NAN_IN_RANK_TESTS` in `crates/check-scirs2-stats/src/expected.rs`: all 18 points, for each of the ten tests. The release is checked with a time limit of 2 seconds.
- Nothing was sent to the crate's authors.
