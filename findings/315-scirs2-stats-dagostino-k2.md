# 315: scirs2-stats dagostino_k2 gives negative p-values and a wrong statistic

- **Crate / version:** scirs2-stats 0.6.6 (`dagostino_k2`; without default features)
- **Severity:** high (silently wrong: p = -0.061 instead of 0.0027, and -11.3 instead of 5.9e-20)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** every sample: the statistic is 2 to 900 times too large, and the p-value has no digit.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_stats::dagostino_k2;
fn main() {
    let normal = Array1::from_iter((0..50).map(|i| f64::from(i * 37 % 50 - 25)));
    let mut outlier = normal.clone();
    outlier[0] = 200.0;
    for (name, x) in [("evenly spread", normal), ("with an outlier", outlier)] {
        println!("{name}: {:?}", dagostino_k2(&x.view()).unwrap());
    }
}
```

Output:

```text
evenly spread: (171.86812467630543, -0.06079452844798827)
with an outlier: (4919.011394040391, -11.297528485613075)
```

## Expected

| Sample | | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|
| evenly spread | K2 | 171.86812467630543 | 11.81140723057891 | 12.877896979960804 (also wrong) |
| | p | -0.06079452844798827 | 0.002723864553571891 | 0.0015980862010938229 (also wrong) |
| with an outlier | K2 | 4919.011394040391 | 88.54658076114374 | 88.54658076114374 |
| | p | -11.297528485613075 | 5.920444196709636e-20 | 5.920444196709659e-20 |

SciPy replaces a skewness of exactly 0 by another number, so its K2 is about 1.07 too large for a symmetric sample.

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). The skewness and kurtosis come from the sums of the fifth patch, the skewness score from D'Agostino (1970) and the kurtosis score from
Anscombe and Glynn (1983), and the p-value from `chi2_sf` of scirs2-core. Fixed in full: all 28 points of the new dataset `normaltest` pass ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 6.0e-13 (tolerance 2e-12).

Off-grid (scratch scan, seed 13102): 80 random samples of 20 to 200 normal or exponential values. The release is wrong at 80, the fix at none (worst 2.5e-14).

## Notes

- Root cause: `calculate_dagostino_test_statistics` in `src/tests/normality.rs`. The kurtosis score is not Anscombe and Glynn's: the mean of the excess kurtosis has the wrong sign, the standard deviation of the kurtosis stands in the place of its skewness, the ratio is a product, and the last
  step is another formula. The p-value is 1 minus an integral by the trapezoidal rule with 100 steps from 0 to K2 / 2, whose sum exceeds 1 and
  grows with K2.
- Checklist step 2: `_mp_normaltest` in `reference/rsv_reference/functions.py`, from the routes of `skewtest` and `kurtosistest` that were tested before; its own tests are in `reference/tests/test_functions.py`.
- List `DAGOSTINO_K2` in `crates/check-scirs2-stats/src/expected.rs`: 26 of 28 points; the other two are samples of equal values, which both refuse.
- Nothing was sent to the crate's authors.
