# 313: scirs2-stats log-rank tests: p = exp(-x) in one, no small p-values in the other

- **Crate / version:** scirs2-stats 0.6.6 (`survival::LogRankTest::compare_two_groups` and `survival::KaplanMeier::log_rank_test`; without default features)
- **Severity:** high (silently wrong: p = 0.020 instead of 0.048)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) `LogRankTest`: every statistic but 0. The p-value is exp(-x) instead of erfc((x / 2)^(1/2)): 2.4 times too small at p = 0.05, 90 times at 5e-4. (2) `KaplanMeier::log_rank_test`: relative error about 1e-16 / p and 1e-11; p-values below 1e-16 are 0.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::survival::{KaplanMeier, LogRankTest};
fn main() {
    let t1 = array![6.0, 7.0, 10.0, 15.0, 19.0, 25.0];
    for t2 in [array![1.0, 2.0, 3.0, 4.0, 11.0, 12.0], array![1.0, 2.0, 3.0, 4.0, 5.0, 5.5]] {
        let e = array![true, true, true, true, true, true];
        println!("LogRankTest: {:?}", LogRankTest::compare_two_groups(t1.view(), e.view(), t2.view(), e.view()).unwrap());
        println!("KaplanMeier: {:?}", KaplanMeier::log_rank_test(t1.as_slice().unwrap(), &[true; 6], t2.as_slice().unwrap(), &[true; 6]).unwrap());
    }
    let (a, b): (Vec<f64>, Vec<f64>) = ((1..=60).map(f64::from).collect(), (101..=160).map(f64::from).collect());
    println!("KaplanMeier, 60 deaths before 60 others: {:?}", KaplanMeier::log_rank_test(&a, &[true; 60], &b, &[true; 60]).unwrap());
}
```

Output:

```text
LogRankTest: (3.897784740538862, 0.02028680223566171)
KaplanMeier: (3.897784740538861, 0.048349821014847305)
LogRankTest: (12.093984200670242, 5.593058958666226e-6)
KaplanMeier: (12.093984200670235, 0.0005058476622114005)
KaplanMeier, 60 deaths before 60 others: (145.91193253152233, 0.0)
```

## Expected

Every line has the right statistic, so only the p-values are compared.

| Statistic | LogRankTest | KaplanMeier::log_rank_test | mpmath (true value) |
|---|---|---|---|
| 3.897784740538862 | 0.02028680223566171 | 0.048349821014847305 | 0.04834982101480384 |
| 12.093984200670242 | 5.593058958666226e-6 | 0.0005058476622114005 | 0.0005058476622104954 |
| 145.91193253152233 | - | 0 | 1.3570442918544761e-33 |

SciPy's `logrank` agrees with mpmath at every point of the dataset, and so does the crate's own third version, `survival::kaplan_meier::log_rank_test`.

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). Both use `chi2_sf` of scirs2-core, which gives the upper tail directly. Fixed in full: all 32 points of the new dataset
`logrank` pass for both ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 5.2e-14 (tolerance 1e-12).

Off-grid (scratch scan, seed 13102): 80 random pairs of samples of 5 to 60 lifetimes with censoring. The release is wrong at 80 (`LogRankTest`) and 13 (`KaplanMeier`), the fix at none (worst 6.4e-14).

## Notes

- Root cause: `LogRankTest::chi_square_survival` in `src/survival/legacy.rs` is marked "Simple exponential approximation for small df": exp(-x / df), which is right for two degrees of freedom only up to a factor in the exponent, and for one not at all.
  `src/survival/mod.rs` returns 1 - P with a series for P.
- Checklist step 2: `_mp_logrank` in `reference/rsv_reference/functions.py` (exact fractions, erfc), tested in `reference/tests/test_functions.py` against a second way to the sums and against SciPy.
- Lists `LOG_RANK_TEST` (32 points) and `KAPLAN_MEIER_LOG_RANK` (26) in `crates/check-scirs2-stats/src/expected.rs`.
- Nothing was sent to the crate's authors.
