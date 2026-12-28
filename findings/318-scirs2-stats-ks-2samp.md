# 318: scirs2-stats ks_2samp gives p = 0 for similar samples, and its second version miscounts ties

- **Crate / version:** scirs2-stats 0.6.6 (`ks_2samp`, which is `tests::normality::ks_2samp`, and `nonparametric::ks_2samp`; without default features)
- **Severity:** high (silently wrong: p = 0 instead of 0.96 for eight values against the same eight moved by 1.5)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) `ks_2samp`, two-sided: every pair of samples with a distance D above 0. (2) `ks_2samp`, one-sided: the p-value is the square root of the one for large samples. (3) `nonparametric::ks_2samp`: a value that occurs more often
  in one sample than in the other, where the distance can be too large; and D (n1 n2 / (n1 + n2))^(1/2) below about 0.05, where the series is cut off.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::{ks_2samp, nonparametric};
fn main() {
    let x = array![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
    let ones = array![1.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    for (name, x, y) in [("shifted by 1.5", x.clone(), x + 1.5), ("equal samples with ties", ones.clone(), ones)] {
        for alternative in ["two-sided", "less", "greater"] {
            let a = ks_2samp(&x.view(), &y.view(), alternative).unwrap();
            let b = nonparametric::ks_2samp(&x.view(), &y.view(), alternative).unwrap();
            println!("{name}, {alternative}: ks_2samp {a:?}, nonparametric::ks_2samp ({:?}, {:?})", b.statistic, b.pvalue);
        }
    }
}
```

Output:

```text
shifted by 1.5, two-sided: ks_2samp (0.25, 0.0), nonparametric::ks_2samp (0.25, 0.9639452436648751)
shifted by 1.5, less: ks_2samp (0.0, 1.0), nonparametric::ks_2samp (0.25, 0.6065306597126334)
shifted by 1.5, greater: ks_2samp (0.25, 0.7788007830714049), nonparametric::ks_2samp (0.0, 1.0)
equal samples with ties, two-sided: ks_2samp (0.0, 1.0), nonparametric::ks_2samp (0.0, 1.0)
equal samples with ties, less: ks_2samp (0.0, 1.0), nonparametric::ks_2samp (0.0, 1.0)
equal samples with ties, greater: ks_2samp (0.0, 1.0), nonparametric::ks_2samp (0.0, 1.0)
```

## Expected

| Samples | Alternative | `ks_2samp` (D, p) | mpmath (true value) | SciPy, method "asymp" |
|---|---|---|---|---|
| moved by 1.5 | two-sided | 0.25, 0 | 0.25, 0.9639452436648751 | 0.25, 0.90625 (another approximation) |
| moved by 1.5 | greater | 0.25, 0.7788007830714049 | 0.25, 0.4723665527410147 | 0.25, 0.4723665527410147 |

The exact two-sided p-value is 0.98. For `nonparametric::ks_2samp` a point of the dataset with ties has D = 0.32 and p = 0.457 instead of 0.2 and 0.938.

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). Both versions share the distances, which are compared after all equal values have been counted, and the p-values:
Kolmogorov's limit distribution with z = D (n1 n2 / (n1 + n2))^(1/2), by its two series, and for one side Hodges's approximation (1958), as in SciPy. Fixed in full: all 291 points of `ks_2samp` with a p-value for large samples pass for both
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 1.5e-14 (tolerance 5e-12). There is still no exact p-value for small samples; the crate has none and says so nowhere, so it is listed as missing.

Off-grid (scratch scan, seeds 13111 to 13114): 240 random pairs of samples of 3 to 70 values, half of them with ties. Two-sided, the release is wrong at 237 of 480 numbers (D and p; `ks_2samp`) and 124 (`nonparametric::ks_2samp`), the fix at none (worst 8.9e-15).

## Notes

- Not one of the leads of part 129: it turned up in the search for private p-value formulas.
- Root cause: `calculate_ks_2samp_p_value` in `src/tests/normality.rs` takes z = D (n / 2)^(1/2) with n = n1 n2 / (n1 + n2), and for z from 0.27 to 1 a formula that is no part of Kolmogorov's distribution and is below 0, so it is cut to 0.
  `src/nonparametric.rs` moves on by one value of each sample at a time and compares after each step.
- `nonparametric::ks_2samp` uses "less" and "greater" the other way round than `ks_2samp` and SciPy. Its documentation does not say which is meant, so the patch leaves the names as they are.
- Checklist step 2: `_mp_ks_2samp` in `reference/rsv_reference/functions.py` was there and tested before ([finding 054](054-statrs-ks-twosample.md)).
- Lists `KS_2SAMP` (90 of 97 two-sided points) and `NONPARAMETRIC_KS_2SAMP` (4 of 97) in `crates/check-scirs2-stats/src/expected.rs`. The one-sided p-values of the release are not compared, because they are another approximation.
- Nothing was sent to the crate's authors.
