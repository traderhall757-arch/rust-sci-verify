# 190: scirs2-stats chi2_contingency and ttest_ind give a p-value where the test is undefined

- **Crate / version:** scirs2-stats 0.6.6 (`contingency::chi2_contingency`, `ttest_ind`; without default features)
- **Severity:** high (silently wrong: a finite statistic and p-value where both are 0 / 0; for equal constant samples p can be far below 0.05)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** `chi2_contingency`: every table with an empty row or column (`chi2_independence` and `chi2_yates` return an error there). `ttest_ind`: two constant samples with the same value, unless both rounded means equal it (about 6 in 10 do not).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::contingency::chi2_contingency;
use scirs2_stats::tests::ttest::{Alternative, ttest_ind};
fn main() {
    // An empty row or column: its expected counts are 0, so (O - E)^2 / E is 0 / 0.
    for t in [array![[0.0, 0.0], [3.0, 4.0]], array![[3.0, 0.0, 5.0], [4.0, 0.0, 2.0], [6.0, 0.0, 1.0]]] {
        let r = chi2_contingency(&t.view(), false, None).unwrap();
        println!("{:?}: statistic = {:?}, p = {:?}, df = {}", t.rows().into_iter().map(|r| r.to_vec()).collect::<Vec<_>>(), r.0, r.1, r.2);
    }
    // Two constant, equal samples: t = 0 / 0.
    for (v, m) in [(2.0, 4), (0.1, 3), (0.1, 4)] {
        let (x, y) = (Array1::from_elem(3, v), Array1::from_elem(m, v));
        let r = ttest_ind(&x.view(), &y.view(), true, Alternative::TwoSided, "propagate").unwrap();
        println!("3 times {v} against {m} times {v}: t = {:?}, p = {:?}", r.statistic, r.pvalue);
    }
}
```

Output:

```text
[[0.0, 0.0], [3.0, 4.0]]: statistic = 0.0, p = 1.0, df = 1
[[3.0, 0.0, 5.0], [4.0, 0.0, 2.0], [6.0, 0.0, 1.0]]: statistic = 3.760817307692308, p = 0.4393422855090455, df = 4
3 times 2 against 4 times 2: t = NaN, p = NaN
3 times 0.1 against 3 times 0.1: t = 0.0, p = 1.0
3 times 0.1 against 4 times 0.1: t = 1.6903085094570336, p = 0.15176111049909813
```

## Expected

| Input | Crate (statistic, p) | True value | SciPy |
|---|---|---|---|
| [[0, 0], [3, 4]] | 0, 1 | undefined (0 / 0) | ValueError |
| [[3, 0, 5], [4, 0, 2], [6, 0, 1]] | 3.76, 0.439 | undefined; 3.76, 0.1525 without the empty column | ValueError |
| 0.1 three times against 0.1 four times | 1.69, 0.152 | undefined (0 / 0) | 1.69, 0.152 (also wrong) |

The rule is the one for poles in `docs/conventions.md`: where a function is undefined, NaN, an infinity or an error is accepted, a finite value is crate
wrong (high severity: question 6, decided 2026-12-24, in `docs/status.md`).

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). A table with an empty row or column is an error in `chi2_contingency` too, and two equal constant samples
give NaN for the statistic and the p-value: the squared deviations of a constant sample are exactly 0. Fixed in full: checked as `scirs2_stats_fix::contingency::chi2_contingency` (also for the G-test) and `tests::ttest::ttest_ind`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), every undefined point is refused or NaN. Constant samples with different values give an infinite statistic and p = 0 or 1, as in SciPy; Welch's test returned an error there. `ttest_1samp` against a constant sample's own value is NaN as well.

## Notes

- Root causes: `src/contingency/mod.rs` skips the cells with E = 0 but counts the empty row or column in the degrees of freedom; `ttest_ind` uses the rounded mean, which can differ
  from n equal values, as in [finding 184](184-anofox-statistics-undefined-tests.md).
- Checklist step 2 (part 98): undefined is decided by exact arithmetic (`_contingency_tags`, `_ttest_ind_tags` in
  `reference/rsv_reference/functions.py`), tested in `reference/tests/test_functions.py` against SciPy's errors.
- On `chi2_contingency` 4 of the 5 tagged tables fail (list `CONTINGENCY_EMPTY`), on `ttest_ind_constant` the 4 of 0.1 out of 6 (`TTEST_CONSTANT`), in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9805)`): 1,000 pairs of equal constant samples of 2 to 30 values: a finite t and p in 589, p below 0.05 in 296
  of them, the smallest 2.7e-9. 1,000 tables of up to 5 x 5 cells with one empty row or column: a finite result in all from `chi2_contingency`, an error in all from `chi2_independence`.
- Gap-map rows `scipy.stats.chi2_contingency` and `scipy.stats.ttest_ind`, where scirs2-stats is the other full match.
- The G-test of `chi2_contingency` accepts the same 4 tables; list `G_TEST_EMPTY` (`chi2_contingency_g`, part 129).
- Nothing was sent to the crate's authors.
