# 184: anofox-statistics chisq_test, t_test and wilcoxon_signed_rank give a p-value where the test is undefined

- **Crate / version:** anofox-statistics 0.10.1 (`categorical::chisq_test`, `t_test`, `wilcoxon_signed_rank` with `exact = false`)
- **Severity:** high (silently wrong: a finite statistic and p-value where both are 0 / 0; for equal constant samples p can be far below 0.05)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** `chisq_test`: every table with an empty row or column. `t_test`: two constant samples with the same value, unless both rounded means equal it (about 6
  in 10 do not). `wilcoxon_signed_rank`: no nonzero difference, in the normal approximation.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::categorical::chisq_test;
use anofox_statistics::{Alternative, TTestKind, t_test, wilcoxon_signed_rank};
fn main() {
    // An empty row or column: its expected counts are 0, so (O - E)^2 / E is 0 / 0.
    for t in [vec![vec![0, 0], vec![3, 4]], vec![vec![3, 0, 5], vec![4, 0, 2], vec![6, 0, 1]]] {
        let r = chisq_test(&t, false).unwrap();
        println!("{t:?}: statistic = {:?}, p = {:?}, df = {:?}", r.statistic, r.p_value, r.df);
    }
    // Two constant, equal samples: t = 0 / 0.
    for (v, m) in [(2.0, 4), (0.1, 3), (0.1, 4)] {
        let r = t_test(&[v; 3], &vec![v; m], TTestKind::Student, Alternative::TwoSided, 0.0, None).unwrap();
        println!("3 times {v} against {m} times {v}: t = {:?}, p = {:?}", r.statistic, r.p_value);
    }
    // No difference left: z = 0 / 0 in the normal approximation.
    let r = wilcoxon_signed_rank(&[1.0; 3], &[1.0; 3], Alternative::TwoSided, true, false, None, None).unwrap();
    println!("differences 0, 0, 0: V = {:?}, p = {:?}", r.statistic, r.p_value);
}
```

Output:

```text
[[0, 0], [3, 4]]: statistic = 0.0, p = 1.0, df = 1.0
[[3, 0, 5], [4, 0, 2], [6, 0, 1]]: statistic = 3.760817307692308, p = 0.4393422855090454, df = 4.0
3 times 2 against 4 times 2: t = NaN, p = NaN
3 times 0.1 against 3 times 0.1: t = 0.0, p = 1.0
3 times 0.1 against 4 times 0.1: t = 1.6903085094570331, p = 0.15176111049909807
differences 0, 0, 0: V = 0.0, p = 1.0
```

## Expected

| Input | Crate (statistic, p) | True value | SciPy |
|---|---|---|---|
| [[0, 0], [3, 4]] | 0, 1 | undefined (0 / 0) | ValueError |
| [[3, 0, 5], [4, 0, 2], [6, 0, 1]] | 3.76, 0.439 | undefined; 3.76, 0.1525 without the empty column | ValueError |
| 0.1 three times against 0.1 four times | 1.69, 0.152 | undefined (0 / 0) | 1.69, 0.152 (also wrong) |
| differences 0, 0, 0 | 0, 1 | undefined (0 / 0) | 0, NaN |

The rule is the one for poles in `docs/conventions.md`: where a function is undefined, NaN, an infinity or an error
is accepted, a finite value is crate wrong (as in [finding 170](170-anofox-statistics-correlation-constant.md); high severity: question 6,
decided 2026-12-24, in `docs/status.md`).

## Notes

- Root causes: `src/categorical/chisq.rs:78` skips the cells with E = 0 but counts the empty row or column in the degrees of freedom, so the
  p-value is not even that of the table without it. `ttest.rs` documents NaN for constant samples, but the rounded mean of n equal
  values can differ from them ((0.1 + 0.1 + 0.1) / 3 = 0.10000000000000002), which leaves a tiny variance and a tiny difference whose
  ratio is arbitrary. `src/nonparametric/wilcoxon.rs:299` returns 0 and 1 when no difference is left; with the exact distribution that is
  right (W+ = 0 is the only outcome), with the normal approximation z is 0 / 0.
- Checklist step 2 (part 98): undefined is decided by exact arithmetic (`_contingency_tags`, `_ttest_ind_tags`, `_wilcoxon_tags` in
  `reference/rsv_reference/functions.py`), tested in `reference/tests/test_functions.py` against SciPy's errors.
- On `chi2_contingency` all 5 tagged tables fail (list `CHISQ_EMPTY`), on `ttest_ind_constant` the 4 of 0.1 out of 6 (`T_TEST_CONSTANT`), on `wilcoxon`
  both tagged points (`WILCOXON_NO_DIFFERENCE`), in `crates/check-anofox-statistics/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9805)`): 1,000 pairs of equal constant samples of 2 to 30 values:
  a finite t and p in 589, p below 0.05 in 296 of them, the smallest 2.7e-9. 1,000 tables of up to 5 x 5 cells with one empty row or column: a finite result in all.
- Gap-map rows `scipy.stats.chi2_contingency`, `scipy.stats.ttest_ind` and `scipy.stats.wilcoxon`.
- No patch is written here; nothing was sent to the crate's authors.
