# 316: scirs2-stats Friedman tests ignore ties, and kruskal_wallis_h and friedman_test take small values for equal ones

- **Crate / version:** scirs2-stats 0.6.6 (`friedman`, `friedman_test` and `kruskal_wallis_h`; without default features)
- **Severity:** high (silently wrong: p = 0.068 instead of 0.037)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) `friedman` and `friedman_test`: data with ties within a row; the statistic is too small. (2) `kruskal_wallis_h` and `friedman_test`: values that are less than 1e-15 apart count as equal, so data of that size have no order.
  (3) The same two: relative error of the p-value about 1e-16 / p; those below 1e-16 are 0. `kruskal_wallis` is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::{friedman, friedman_test, kruskal_wallis, kruskal_wallis_h};
fn main() {
    let ties = array![[1.0, 2.0, 2.0], [1.0, 1.0, 2.0], [1.0, 2.0, 3.0], [2.0, 2.0, 3.0]];
    let r = friedman_test(&ties.view()).unwrap();
    println!("ties: friedman {:?}, friedman_test ({:?}, {:?})", friedman(&ties.view()).unwrap(), r.statistic, r.pvalue);
    for scale in [1.0, 1e-16] {
        let g = [array![1.0, 2.0, 3.0, 4.0], array![5.0, 6.0, 7.0, 8.0], array![9.0, 10.0, 11.0, 12.0]].map(|v| v * scale);
        let g = g.each_ref().map(|v| v.view());
        let r = kruskal_wallis_h(&g).unwrap();
        println!("times {scale:?}: kruskal_wallis {:?}, kruskal_wallis_h ({:?}, {:?})", kruskal_wallis(&g).unwrap(), r.statistic, r.pvalue);
    }
    let long: Vec<_> = (0..3).map(|k| (0..60).map(|i| f64::from(60 * k + i)).collect::<scirs2_core::ndarray::Array1<f64>>()).collect();
    let long: Vec<_> = long.iter().map(|v| v.view()).collect();
    let r = kruskal_wallis_h(&long).unwrap();
    println!("3 x 60: kruskal_wallis {:?}, kruskal_wallis_h ({:?}, {:?})", kruskal_wallis(&long).unwrap(), r.statistic, r.pvalue);
}
```

Output:

```text
ties: friedman (5.375, 0.06805085402501022), friedman_test (5.375, 0.06805085402501021)
times 1.0: kruskal_wallis (9.846153846153847, 0.0072767064993324955), kruskal_wallis_h (9.846153846153847, 0.007276706499332541)
times 1e-16: kruskal_wallis (9.846153846153847, 0.0072767064993324955), kruskal_wallis_h (2.000000000000024, 0.36787944117143734)
3 x 60: kruskal_wallis (159.1160220994475, 2.8079851707223815e-35), kruskal_wallis_h (159.1160220994475, 0.0)
```

## Expected

| Data | Function | Crate (statistic, p) | mpmath (true value) | SciPy |
|---|---|---|---|---|
| with ties | `friedman`, `friedman_test` | 5.375, 0.0680508540250102 | 6.615384615384615, 0.03660053915427093 | the same as mpmath |
| 1 to 12, times 1e-16 | `kruskal_wallis_h` | 2.000000000000024, 0.36787944117143734 | 9.846153846153847, 0.007276706499332492 | the same as mpmath |
| 0 to 179 in three groups | `kruskal_wallis_h` | 159.1160220994475, 0 | 159.1160220994475, 2.8079851707224e-35 | 159.1160220994475, 2.807985170722381e-35 |

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). The two versions of each test share a statistic, which divides by the sum of squares of the ranks as they are, with their ties, and
adds up squares of distances from the mean rank, so that nothing cancels. Only equal values are ties. The p-value is `chi2_sf` of scirs2-core. When every row consists of equal values, the statistic is 0 / 0 and now NaN: the test `test_friedman_samedata`
expected 0, and the patch corrects it. A NaN in the data gives NaN ([part 130's notes](../docs/status.md)). Fixed in full: all 37 points of the new dataset `kruskal` and 31 of `friedmanchisquare` pass for both versions
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 4.5e-15 (tolerance 1e-12).

Off-grid (scratch scan, seed 13102): 80 random sets of 2 to 5 groups and 58 tables, some with ties, some times 1e-17 or 1e200. The release is wrong at 26 (`kruskal_wallis_h`), 17 (`friedman`) and 31 (`friedman_test`), the fix at none (worst 2.4e-13, for a statistic of 0.025).

## Notes

- Root cause: `src/nonparametric.rs` compares with `abs() < 1e-15` and returns 1 - P; its Friedman statistic and the one in `src/tests/nonparametric.rs` are the formula for data without ties.
- Checklist step 2: `_mp_kruskal` and `_mp_friedmanchisquare` in `reference/rsv_reference/functions.py` (exact fractions), tested in `reference/tests/test_functions.py` against the other form of the statistics.
- Lists `KRUSKAL_WALLIS_H` (10 of 37 points), `FRIEDMAN` (6 of 31) and `FRIEDMAN_TEST` (15 of 31) in `crates/check-scirs2-stats/src/expected.rs`.
- Nothing was sent to the crate's authors.
