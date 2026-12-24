# 120: anofox-statistics chisq_test applies Yates' correction without the min(0.5, |O - E|) clamp

- **Crate / version:** anofox-statistics 0.10.1 (`categorical::chisq_test` with `correction = true`)
- **Severity:** high (silently wrong p-values on 2 x 2 tables: 0.75 instead of 1, 0.014 instead of 1)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** 2 x 2 tables with Yates' correction where |O - E| < 0.5 (in a 2 x 2 table all four differences have the same size).
  The statistic and p-value of every other table are right, apart from findings 184 and 186.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::categorical::chisq_test;
fn main() {
    // With Yates' correction, |O - E| is reduced by min(0.5, |O - E|) (R's chisq.test, SciPy),
    // so every table below has statistic 0 and p-value 1.
    for t in [vec![vec![10, 10], vec![10, 10]], vec![vec![7, 8], vec![8, 9]], vec![vec![24, 1], vec![1, 0]]] {
        let r = chisq_test(&t, true).unwrap();
        println!("{:?}: statistic = {:?}, p = {:?}", t, r.statistic, r.p_value);
    }
}
```

Output:

```text
[[10, 10], [10, 10]]: statistic = 0.1, p = 0.7518296340458492
[[7, 8], [8, 9]]: statistic = 0.11072664359861592, p = 0.7393183742123666
[[24, 1], [1, 0]]: statistic = 5.990400000000001, p = 0.014383940298615611
```

## Expected

| Table, corrected | Crate (statistic, p) | True value | SciPy |
|---|---|---|---|
| [[10, 10], [10, 10]] | 0.1, 0.7518296340458492 | 0, 1 | 0, 1 |
| [[7, 8], [8, 9]] | 0.11072664359861592, 0.7393183742123666 | 0, 1 | 0, 1 |
| [[24, 1], [1, 0]] | 5.990400000000001, 0.014383940298615611 | 0, 1 | 0, 1 |

All three tables have |O - E| < 0.5 in every cell, so the corrected statistic is 0 and the p-value 1, by exact
fractions. SciPy and R's `chisq.test`, which the crate names as its model, subtract min(0.5, |O - E|).

## Notes

- Root cause: `src/categorical/chisq.rs:79-81` uses `(o - e).abs() - 0.5`, which goes negative
  when |O - E| < 0.5 and is then squared, adding to the statistic.
- Checklist step 2 (part 98): `_mp_chi2_contingency` in `reference/rsv_reference/functions.py` (the statistic in exact fractions, the p-value
  as the regularized incomplete gamma function), tested in `reference/tests/test_functions.py` against N (sum O^2 / (R C) - 1),
  the 2 x 2 determinant formula, closed forms of the p-value and a plain double evaluation that stays inside the tolerance.
- On `chi2_contingency` the three tables above fail (list `CHISQ_YATES`); on `chi2_contingency_near` [[3, 999998], [4, 1000003]] with
  |O - E| = 0.499997, where p = 0.9999937 instead of 1 (list `CHISQ_YATES_NEAR`), both in `crates/check-anofox-statistics/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9801, 3,991 random 2 x 2 tables with cells 0 to 50, half with the correction: all 101 with
  the correction and |O - E| < 0.5 are wrong, the p-value by up to 0.94; the other 3,890 are right to 1.5e-14. Another 1,996 tables of up
  to 6 x 6 cells are right too. The part 63d scan (seed 64) found the same for 267 of 4,995 tables.
- Gap-map row `scipy.stats.chi2_contingency`.
- No patch is written here; nothing was sent to the crate's authors.
