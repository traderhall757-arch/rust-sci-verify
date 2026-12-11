# 120: anofox-statistics chisq_test applies Yates' correction without the min(0.5, |O - E|) clamp

- **Crate / version:** anofox-statistics 0.10.1 (`categorical::chisq_test` with `correction = true`)
- **Severity:** high (silently wrong p-values on 2 x 2 tables: 0.75 instead of 1, 0.014 instead of 1)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** 2 x 2 tables with Yates' correction where some cell has |O - E| < 0.5. Every other table (and every table without the correction) is right.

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

All three tables have |O - E| < 0.5 in every cell, so the corrected statistic is 0 and the
p-value is 1. SciPy 1.18.1 `chi2_contingency(t, correction=True)` and R's `chisq.test` give
statistic 0 and p = 1 for each; the exact value follows from the definition (Yates' term
max(0, |O - E| - 0.5)) computed in exact fractions.

## Notes

- Root cause: `src/categorical/chisq.rs:79-81` uses `(o - e).abs() - 0.5`, which goes negative
  when |O - E| < 0.5 and is then squared, adding to the statistic. SciPy and R subtract
  `min(0.5, |O - E|)`.
- Off-grid (part 63d scratch scan, seed 64, 4,995 random 2 x 2 tables with cells uniform in
  0..50, correction on): the 267 tables with some |O - E| < 0.5 all have a wrong statistic
  (largest p-value error 0.986, at [[24, 1], [1, 0]]); the other 4,728 agree with SciPy to
  1e-12.
- Gap-map row `scipy.stats.chi2_contingency` (`docs/gap-map/spot-checks.csv`).
