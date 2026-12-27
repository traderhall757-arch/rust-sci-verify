# 320: scirs2-stats fast versions of the Pearson correlation give 0 or an error for large and small samples, and one panics

- **Crate / version:** scirs2-stats 0.6.6 (`pearson_r_simd`, `pearson_r_simd_enhanced`, `corrcoef_matrix_simd`, `corrcoef_parallel_simd`, `corrcoef_parallel_enhanced`, `simd_pearson_correlation_matrix`, `correlation_matrix_parallel_advanced`,
  `partial_correlation_simd`, `simd_enhanced_core::correlation_simd_enhanced` and `correlation_ultra_simd`; without default features)
- **Severity:** high (silently wrong at ordinary sizes: 0 in a matrix of correlations, where r = 0.8, for samples of about 1e-9; a panic for a matrix of 1,000 rows)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) spreads below about 1e-8: an error, or 0 in a matrix. (2) Spreads whose fourth powers overflow, above about 1e77: 0, then NaN. (3) `correlation_simd_enhanced` and `correlation_ultra_simd`: also samples far from 0 for their spread, such as 1e9 to 1e9 + 5.
  (4) `correlation_matrix_parallel_advanced`: every matrix in row-major order, the default, with 1,000 rows or more.
  (5) The matrices: a constant column, whose correlation does not exist, gets 0.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, Array2, Axis, stack};
use scirs2_stats::simd_enhanced_core::correlation_simd_enhanced;
use scirs2_stats::{corrcoef_matrix_simd, corrcoef_parallel_simd, correlation_matrix_parallel_advanced, pearson_r, pearson_r_simd, pearson_r_simd_enhanced};
fn main() {
    let show = |r: Result<f64, _>| r.map_err(|_: scirs2_stats::error::StatsError| "an error");
    let x = Array1::from(vec![1.0, 2.0, 3.0, 4.0, 5.0]);
    let y = Array1::from(vec![2.0, 1.0, 4.0, 3.0, 5.0]);
    for (scale, offset) in [(1.0, 0.0), (1e-9, 0.0), (1e100, 0.0), (1.0, 1e9)] {
        let (x, y) = (&x * scale + offset, &y * scale + offset);
        let (a, b) = (x.view(), y.view());
        let columns = stack(Axis(1), &[a, b]).unwrap();
        println!("times {scale:?} plus {offset:?}: pearson_r {:?}", show(pearson_r(&a, &b)));
        println!("  pearson_r_simd {:?}, pearson_r_simd_enhanced {:?}", show(pearson_r_simd(&a, &b)), show(pearson_r_simd_enhanced(&a, &b)));
        println!("  correlation_simd_enhanced {:?}", show(correlation_simd_enhanced(&a, &b)));
        println!("  corrcoef_matrix_simd {:?}", show(corrcoef_matrix_simd(&columns.view()).map(|m| m[[0, 1]])));
        println!("  corrcoef_parallel_simd {:?}", show(corrcoef_parallel_simd(&columns.view(), "pearson").map(|m| m[[0, 1]])));
    }
    let rows = Array2::from_shape_fn((1000, 2), |(i, j)| ((i * (j + 3) * 7919) % 997) as f64);
    let r = std::panic::catch_unwind(|| correlation_matrix_parallel_advanced(&rows.view()).is_ok());
    println!("1000 rows: correlation_matrix_parallel_advanced panics: {}", r.is_err());
}
```

Output (without the message of the panic):

```text
times 1.0 plus 0.0: pearson_r Ok(0.8)
  pearson_r_simd Ok(0.8), pearson_r_simd_enhanced Ok(0.8)
  correlation_simd_enhanced Ok(0.8)
  corrcoef_matrix_simd Ok(0.8)
  corrcoef_parallel_simd Ok(0.8)
times 1e-9 plus 0.0: pearson_r Err("an error")
  pearson_r_simd Err("an error"), pearson_r_simd_enhanced Err("an error")
  correlation_simd_enhanced Err("an error")
  corrcoef_matrix_simd Ok(0.0)
  corrcoef_parallel_simd Ok(0.0)
times 1e100 plus 0.0: pearson_r Ok(0.0)
  pearson_r_simd Ok(0.0), pearson_r_simd_enhanced Ok(0.0)
  correlation_simd_enhanced Ok(0.0)
  corrcoef_matrix_simd Ok(0.0)
  corrcoef_parallel_simd Ok(0.0)
times 1.0 plus 1000000000.0: pearson_r Ok(0.8)
  pearson_r_simd Ok(0.8), pearson_r_simd_enhanced Ok(0.8)
  correlation_simd_enhanced Err("an error")
  corrcoef_matrix_simd Ok(0.8)
  corrcoef_parallel_simd Ok(0.8)
1000 rows: correlation_matrix_parallel_advanced panics: true
```

## Expected

| Samples | Function | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|
| times 1e-9 | `corrcoef_matrix_simd`, `corrcoef_parallel_simd` | 0 | 0.8 | 0.8 |
| times 1e-9 | `pearson_r_simd`, `pearson_r_simd_enhanced`, `correlation_simd_enhanced` | error "zero variance" | 0.8 | 0.8 |
| times 1e100 | all five | 0 | 0.8 | 0.8 |
| plus 1e9 | `correlation_simd_enhanced` | error "zero variance" | 0.8 | 0.8 |

## Fix

Milestone 14, part 130 (2026-12-27): [the seventh scirs2-stats patch](../fixes/scirs2-stats/0007-Give-every-correlation-the-same-values-and-NaN-besid.patch), held, not submitted (rule 8). All of them now call the code of `pearson_r` (second and third patch), so every name gives the same bits. The correlation with a constant column is NaN in a matrix, and `corrcoef_parallel_enhanced` returns an error for it, as `corrcoef` does.
`corrcoef_parallel_simd` returned a matrix of zeros for a method it does not have, such as "kendall"; it is an error now. `partial_correlation_simd` lacked the intercept for two or more controls. Fixed in full: `pearsonr` (61 points, coefficients only), `pearsonr_offset` (36) and `partial_corr` (54) pass for all of them
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 1.0e-15 (tolerances 1e-12 and 2e-12). `correlation_matrix_parallel_advanced` and `corrcoef_simd` are not in the fix crate; the crate's own test `test_every_name_gives_the_same_correlation` covers them.

Off-grid (scratch scan, seed 13121): 320 random pairs of samples of 5 to 200 values. With the fix, all nine functions of two samples are right at all of them. In the release, 65 to 78 of the 80 pairs of random sizes 10^U(-290, 290) are wrong for each function, and of the 80 pairs around 1e3 to 1e10, 58 for `correlation_simd_enhanced` and `correlation_ultra_simd` and 1 to 3 (worst 1.8e-11) for the rest. All are right at the other 160 pairs.

## Notes

- Root cause: each function repeats what findings [174](174-scirs2-stats-pearsonr-scale.md) and [303](303-scirs2-stats-correlation-offset.md) describe for `pearsonr`: the sums of squares are compared with the machine epsilon and multiplied before the square root. `correlation_simd_enhanced` subtracts products of the sums
  instead of subtracting the mean first. The panic: `mean_parallel_enhanced` asks a column of the matrix for a contiguous slice.
- Right before and after: `spearman_r_simd` and `simd_spearman_correlation_batch` on `spearmanr`. The second never returned for a sample with a NaN.
- `mean_parallel_enhanced` and `variance_parallel_enhanced` still panic for a view that is not contiguous and has 1,000 values or more, for their other callers.
- Not compared: the copies in `parallel_enhanced_advanced`, `simd_enhanced_v6`, `parallel_advanced_v3`, `advanced_simd_stats`, `memory_optimization_advanced` and `parallel_stats_advanced`, `stable_correlation` and `masked_corrcoef`.
- Checklist step 2: the datasets `pearsonr`, `pearsonr_offset` and `partial_corr` and their routes were there and tested before.
- Lists `PEARSON_R_SIMD`, `PEARSON_R_SIMD_OFFSET`, `CORRELATION_SIMD_ENHANCED`, `CORRELATION_SIMD_ENHANCED_OFFSET`, `SIMD_PEARSON_CORRELATION_MATRIX`, `CORRCOEF_MATRIX_SIMD`, `CORRELATION_MATRIX_PARALLEL_ADVANCED` and `PARTIAL_CORRELATION_SIMD` in `crates/check-scirs2-stats/src/expected.rs`: 306 points of nine functions.
- Nothing was sent to the crate's authors.
