# 170: anofox-statistics spearman, kendall and sometimes pearson give a coefficient and p = 1 for constant samples

- **Crate / version:** anofox-statistics 0.10.1 (`correlation::spearman`, `correlation::kendall`, `correlation::pearson`)
- **Severity:** high (silently wrong: a finite coefficient and p-value where both are undefined)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** a constant x or y (or both), where the coefficient is 0 / 0. `spearman` and `kendall`
  (tau-b; tau-c too, `kendall.rs:91`) always return 0 with p = 1; `pearson` returns NaN, as it documents, only if
  the rounded mean equals the constant, and otherwise a coefficient near 1e-16 or 0 with p = 1.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::correlation::{KendallVariant, kendall, pearson, spearman};
fn main() {
    let y = [1.0, 2.0, 4.0];
    for c in [2.0, 0.1] {
        let x = [c; 3];
        let (p, s) = (pearson(&x, &y, None).unwrap(), spearman(&x, &y, None).unwrap());
        let k = kendall(&x, &y, KendallVariant::TauB).unwrap();
        println!("x = [{c}; 3]: pearson {:?} {:?}, spearman {:?} {:?}, kendall {:?} {:?}",
            p.estimate, p.p_value, s.estimate, s.p_value, k.estimate, k.p_value);
    }
}
```

Output:

```text
x = [2; 3]: pearson NaN NaN, spearman 0.0 1.0, kendall 0.0 1.0
x = [0.1; 3]: pearson 1.18687833744435e-16 1.0, spearman 0.0 1.0, kendall 0.0 1.0
```

## Expected

| Input, y = [1, 2, 4] | Crate (coefficient, p) | True value | SciPy |
|---|---|---|---|
| x = [2, 2, 2], spearman and kendall | 0, 1 | undefined (0 / 0) | NaN, NaN |
| x = [0.1, 0.1, 0.1], pearson | 1.18687833744435e-16, 1 | undefined (0 / 0) | NaN, NaN |
| x = [0.1, 0.1, 0.1], spearman and kendall | 0, 1 | undefined (0 / 0) | NaN, NaN |

The rule is the one for poles in `docs/conventions.md`: where a function is undefined, NaN, an
infinity or an error is accepted, a finite value is crate wrong. R returns NA there, as the
documentation of the crate's own `pearson` says.

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The sums of a constant sample about its first value are exactly 0, and then every result is NaN and there is no interval: for `pearson`, `spearman` and `kendall`'s tau-b and tau-c. tau-a has no division by 0 and stays 0, with NaN for its test. All points of `pearsonr`, `spearmanr` and `kendalltau` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md)).

What changes for users: NaN in place of 0 and p = 1, as in R and SciPy.

## Notes

- Root cause: `src/correlation/spearman.rs:62` and `kendall.rs:78` return 0.0 for a zero
  denominator, and `kendall.rs:301-309` z = 0 and p = 1 for a zero variance. `pearson.rs:57` tests the
  standard deviation, which is not 0 when the rounded mean of n equal values differs from them:
  (0.1 + 0.1 + 0.1) / 3 = 0.10000000000000002.
- Drafts 088 and 100 had recorded the zeros as a convention difference; the repository's
  convention says otherwise. The severity follows findings 003 and 018 (finite values at poles).
- On the datasets every constant sample fails in `spearman` (4 of 4) and `kendall` (4 of 4), and
  x = 0.1 three times in `pearson` (1 of 4); lists `SPEARMAN_CONSTANT`, `KENDALL_CONSTANT` and
  `PEARSON_CONSTANT` in `crates/check-anofox-statistics/src/expected.rs`. Undefined is decided by
  exact arithmetic: all values of a sample equal (`_corr_tags`).
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9606)`): 1,500 samples
  with one constant sample of n = 3 to 30 equal values: `spearman` 503 of 503 and `kendall` 529 of 529 give 0 and 1,
  `pearson` a finite coefficient (at most 2.1e-16 in size) and p = 1 in 255 of 468. scirs2-stats
  0.6.6 returns an error in all 1,500.
- Gap-map rows `scipy.stats.spearmanr`, `scipy.stats.kendalltau` and `scipy.stats.pearsonr`.
- Nothing was sent to the crate's authors.
