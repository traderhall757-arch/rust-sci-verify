# 307: scirs2-stats mann_whitney_u corrects a U at its centre and takes close values for ties

- **Crate / version:** scirs2-stats 0.6.6 (`mann_whitney_u`; without default features)
- **Severity:** high (silently wrong: 0.70 instead of 1; p = 1 instead of 0.016 for the same ranks in a smaller unit)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) Two-sided tests with the continuity correction where U equals its expected value n1 n2 / 2: p is below 1, although nothing speaks for a difference.
  (2) Values closer than 1e-15 to each other, for example measurements of 1e-16 in SI units: they are taken for ties, up to one tie of all values.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::mann_whitney_u;
fn main() {
    // U is 2, its expected value: nothing speaks for a difference.
    let (x, y) = (array![1.0, 4.0], array![2.0, 3.0]);
    println!("U at its centre: {:?}", mann_whitney_u(&x.view(), &y.view(), "two-sided", true).unwrap().pvalue);
    // The ranks do not depend on the unit.
    let (x, y) = (array![1.0, 2.0, 3.0, 4.0, 5.0], array![4.5, 6.0, 7.0, 8.0, 9.0]);
    for unit in [1.0, 1e-15, 3e-16, 1e-16, 1e-17] {
        let r = mann_whitney_u(&(&x * unit).view(), &(&y * unit).view(), "two-sided", false).unwrap();
        println!("times {unit:e}: U = {:?}, p = {:?}", r.statistic, r.pvalue);
    }
}
```

Output:

```text
U at its centre: 0.6985353583033387
times 1e0: U = 1.0, p = 0.016293603621028534
times 1e-15: U = 2.0, p = 0.02732847198760489
times 3e-16: U = 1.5, p = 0.013906296895346074
times 1e-16: U = 12.5, p = 1.0
times 1e-17: U = 12.5, p = 1.0
```

## Expected

| Input | Crate (U, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 4) and (2, 3), correction | 2, 0.6985353583033387 | 2, 1 | 2, 1 |
| 1 to 5 against 4.5, 6, 7, 8, 9 | 1, 0.016293603621028534 | 1, 0.016293603621028527 | 1, 0.016293603621028527 |
| the same times 1e-15 | 2, 0.02732847198760489 | 1, 0.016293603621028527 | 1, 0.016293603621028527 |
| the same times 3e-16 | 1.5, 0.013906296895346074 | 1, 0.016293603621028527 | 1, 0.016293603621028527 |
| the same times 1e-17 | 12.5, 1 | 1, 0.016293603621028527 | 1, 0.016293603621028527 |

The ranks do not depend on the unit.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The function shares the
normal approximation with `mann_whitney` ([finding 221](221-scirs2-stats-mann-whitney.md)): the correction makes a p-value larger, at most 1, and only equal values are ties. Fixed in full: checked as `scirs2_stats_fix::nonparametric::mann_whitney_u` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all
390 points pass (2 failed), worst 1.9e-15.

Off-grid (scratch scan, seed 12905): 2,400 pairs of samples, ordinary, with ties, times 1e-17 and of any size 10^U(-300, 300): the release is wrong at 5, 0, 598 and 277 of 600 each, the fix at none (worst 9.9e-16). If all values are equal
the p-value is 1 with the correction and NaN without it, as in SciPy; the release gave 1.

## Notes

- Root cause: `src/nonparametric.rs` takes the absolute value of (|U - mean| - 1/2) / sd, which is 1/2 / sd at the centre; and `rank_data_f64` compares neighbours with the absolute limit 1e-15,
  as `wilcoxon_signed_rank` does (findings [194](194-scirs2-stats-wilcoxon-continuity.md) and [195](195-scirs2-stats-wilcoxon-small-differences.md)). `kruskal_wallis_h` uses the same function and is mended with it.
- Checklist step 2: `_mp_mannwhitneyu` and the dataset `mannwhitneyu` of finding 221, with its tests.
- List `MANN_WHITNEY_U` in `crates/check-scirs2-stats/src/expected.rs`: the 2 points with U at its centre and the correction.
- Nothing was sent to the crate's authors.
