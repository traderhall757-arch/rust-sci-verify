# 192: scirs2-stats chi-square tests lose digits of the statistic for large, nearly independent tables

- **Crate / version:** scirs2-stats 0.6.6 (`chi2_independence`, `chi2_yates`, `contingency::chi2_contingency`; without default features)
- **Severity:** low (inaccuracy: up to 1.2e-5 in a statistic near 0; the p-value stays right to 1e-11)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** tables with large counts whose |O - E| is small against E, such as two groups of millions with nearly the same rate.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::chi2_independence;
use scirs2_stats::contingency::chi2_contingency;
fn main() {
    // Two groups with nearly the same rate.
    for t in [[100000, 900001, 100011, 899996], [10000000, 90000001, 10000011, 89999996], [99999999, 100000000, 100000000, 100000003i64]] {
        let a = array![[t[0], t[1]], [t[2], t[3]]];
        let r = chi2_independence::<f64, i64>(&a.view()).unwrap();
        let q = chi2_contingency(&a.mapv(|v| v as f64).view(), false, None).unwrap();
        println!("{t:?}: statistic = {:?} and {:?}, p = {:?} and {:?}", r.statistic, q.0, r.p_value, q.1);
    }
}
```

Output:

```text
[100000, 900001, 100011, 899996]: statistic = 0.0006008557108711719 and 0.0006008557108711719, p = 0.980443926156118 and 0.980443926156118
[10000000, 90000001, 10000011, 89999996]: statistic = 6.0088855715135735e-6 and 6.0088855715135735e-6, p = 0.9980441452756788 and 0.9980441452756788
[99999999, 100000000, 100000000, 100000003]: statistic = 9.999999651976784e-9 and 9.999999651976784e-9, p = 0.9999202115454411 and 0.9999202115454411
```

## Expected

| Table | Crate statistic | mpmath (true value) | SciPy |
|---|---|---|---|
| [[100000, 900001], [100011, 899996]] | 0.0006008557108711719 | 0.0006008557108722197 | as the crate (also wrong) |
| [[10000000, 90000001], [10000011, 89999996]] | 6.0088855715135735e-6 | 6.008885570905539e-6 | as the crate (also wrong) |
| [[99999999, 100000000], [100000000, 100000003]] | 9.999999651976784e-9 | 9.99999955000001e-9 | as the crate (also wrong) |

The second route is the determinant formula N (ad - bc)^2 / (R1 R2 C1 C2) in whole numbers.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The statistic is the sum of (O N - R C)^2 / (N R C), whose
difference is exact for counts. Fixed in full: checked as `scirs2_stats_fix::tests::chi2_test::chi2_independence`, `chi2_yates` and `contingency::chi2_contingency` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), every point of `chi2_contingency_near` passes, worst 1.8e-16. `chi2_gof` without expected
values has the same difference, n O - N, now.

Off-grid (scratch scan, seed 12905): 1,200 tables next to independence with counts up to 1e8: the release is wrong at 455, the fix at none (worst 4.5e-16); 800 `chi2_gof` tests of nearly equal counts up to 1e9: 116 and none (2.2e-15).

## Notes

- Root cause: as in [finding 186](186-anofox-statistics-chisq-near-independence.md): E is rounded before it is subtracted (`src/tests/chi2_test.rs`, `src/contingency/mod.rs`).
- Checklist step 2 (part 98): `_mp_chi2_contingency` in `reference/rsv_reference/functions.py` (the statistic in exact fractions, the p-value
  as the regularized incomplete gamma function), tested in `reference/tests/test_functions.py` against N (sum O^2 / (R C) - 1),
  the 2 x 2 determinant formula, closed forms of the p-value and a plain double evaluation that stays inside the tolerance.
- On `chi2_contingency_near` 10 of 16 points fail in both forms of the test, by 2.7e-13 to 1.1e-10 in the statistic; list `CONTINGENCY_NEAR` in
  `crates/check-scirs2-stats/src/expected.rs`. SciPy fails the same 10.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9806, 1,451 pairs of groups of 1e4 to 1e10: the same errors as finding 186.
- Gap-map row `scipy.stats.chi2_contingency`, where scirs2-stats is the other full match.
- Nothing was sent to the crate's authors.
