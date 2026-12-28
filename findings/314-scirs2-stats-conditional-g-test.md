# 314: scirs2-stats GSquaredTest gives p = 0 or 1 for most statistics

- **Crate / version:** scirs2-stats 0.6.6 (`causal::conditional_independence::GSquaredTest`; without default features)
- **Severity:** high (silently wrong: p = 0 instead of 0.045; p = 1 instead of 3.7e-8, so a strong dependence passes as independence)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** every statistic G above the degrees of freedom plus 2: p = 0 for 1 and 2 degrees of freedom, 1 for more. Smaller statistics have about 12 digits. The test decides about edges in the crate's causal discovery.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array2;
use scirs2_stats::causal::conditional_independence::{ConditionalIndependenceTest, GSquaredTest};
fn main() {
    // Counts of (x, y): the two are independent, weakly and strongly dependent
    for table in [[25, 25, 25, 25], [30, 20, 20, 30], [35, 15, 15, 35], [40, 10, 10, 40], [45, 5, 5, 45]] {
        let mut rows = vec![];
        for (cell, count) in table.into_iter().enumerate() {
            for _ in 0..count {
                rows.extend([(cell / 2) as f64, (cell % 2) as f64]);
            }
        }
        let data = Array2::from_shape_vec((100, 2), rows).unwrap();
        let r = GSquaredTest::new(0.05, 0).test(0, 1, &[], data.view()).unwrap();
        println!("{table:?}: G = {:?}, p = {:?}, reject: {}", r.statistic, r.p_value, r.reject);
    }
}
```

Output:

```text
[25, 25, 25, 25]: G = 0.0, p = 1.0, reject: false
[30, 20, 20, 30]: G = 4.027102710137775, p = 0.0, reject: true
[35, 15, 15, 35]: G = 16.456575701010358, p = 0.0, reject: true
[40, 10, 10, 40]: G = 38.5489514043515, p = 0.0, reject: true
[45, 5, 5, 45]: G = 73.61284143369943, p = 0.0, reject: true
```

## Expected

| Counts | G | Crate, p | mpmath (true value) |
|---|---|---|---|
| 30, 20, 20, 30 | 4.027102710137775 | 0 | 0.044774772329244206 |
| 35, 15, 15, 35 | 16.456575701010358 | 0 | 4.977722429407603e-5 |
| 40, 10, 10, 40 | 38.5489514043515 | 0 | 5.339745052434077e-10 |
| 45, 5, 5, 45 | 73.61284143369943 | 0 | 9.504433610923678e-18 |

At a point of the dataset with four degrees of freedom G is 40.31 and p is 1 instead of 3.733092750740124e-8, and SciPy's `chi2_contingency` with `lambda_="log-likelihood"` gives that value too.

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). The p-value is `chi2_sf` of scirs2-core. The statistic comes from the table of the third patch
([finding 309](309-scirs2-stats-g-test.md)), whose terms do not cancel close to independence. Fixed in full: all 31 points of `chi2_contingency_g` that stand for observations pass, given as so many rows
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 3.9e-15 (tolerance 5e-13).

Off-grid (scratch scan, seed 13102): 80 random sets of 30 to 400 observations, half of them with a third variable. The release is wrong at 76, the fix at none (worst 2e-14).

## Notes

- Root cause: `upper_gamma_cf` in `src/causal/conditional_independence.rs`. Lentz's method starts with C = 1e-30 where it needs the reciprocal, and every C below 1e-30 is raised to 1e-30, the negative ones too. The first factor is then almost 0 or almost infinite, and the
  result is cut to 0 or 1.
- Checklist step 2: the dataset and its route were made for [finding 309](309-scirs2-stats-g-test.md).
- List `G_SQUARED_TEST` in `crates/check-scirs2-stats/src/expected.rs`: 12 of 31 points. The points with a correction, with an empty row or column (which observations cannot have) and with more than 100,000 counts are left out.
- Nothing was sent to the crate's authors.
