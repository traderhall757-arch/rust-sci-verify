# 275: statskit wilcoxon and mann_whitney p-values have about 7 correct decimals, and small ones none

- **Crate / version:** statskit 0.4.0 (`stats::wilcoxon` beyond 20 nonzero differences or with ties; `stats::mann_whitney` always)
- **Severity:** high (silently wrong: p = 0 where it is 2.3e-26; 0.4% off at 1e-9)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** every p-value of the normal approximation. The error is up to 1.4e-7 in absolute terms: 1e-6 of p for a p above 0.001, 1e-3 at 1e-6, 4e-3 at 1e-9, and p = 0 below
  about 1e-16. p = 1 comes out as 0.999999999. The exact p-values of `wilcoxon` (up to 20 differences without ties) and its statistic are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statskit@=0.4.0
use statskit::{mann_whitney, wilcoxon};

fn main() {
    // 25 and 60 pairs, all differences positive.
    for n in [25, 60, 150] {
        let d: Vec<f64> = (1..=n).map(f64::from).collect();
        let r = wilcoxon(&d, &vec![0.0; d.len()], 0.05);
        println!("wilcoxon, n = {n}: W = {:?}, p = {:?}", r.statistic, r.p_value);
    }
    // Two samples of 3, the middle ones equal in rank sum; and two of 40 that don't overlap.
    let r = mann_whitney(&[1.0, 4.0, 6.0], &[2.0, 3.0, 5.0], 0.05);
    println!("mann_whitney, 3 and 3: p = {:?}", r.p_value);
    let (x, y): (Vec<f64>, Vec<f64>) = ((0..40).map(f64::from).collect(), (40..80).map(f64::from).collect());
    println!("mann_whitney, 40 and 40: p = {:?}", mann_whitney(&x, &y, 0.05).p_value);
}
```

Output:

```text
wilcoxon, n = 25: W = -0.0, p = 1.2299990443942477e-5
wilcoxon, n = 60: W = -0.0, p = 1.638733593267716e-11
wilcoxon, n = 150: W = -0.0, p = 0.0
mann_whitney, 3 and 3: p = 0.9999999989999999
mann_whitney, 40 and 40: p = 1.4432899320127035e-14
```

## Expected

| Input | Crate p | mpmath (true value) | SciPy |
|---|---|---|---|
| wilcoxon, differences 1 to 25 | 1.2299990443942477e-5 | 1.2290322210248429e-5 | 1.2290322210248409e-05 |
| 1 to 60 | 1.638733593267716e-11 | 1.6295557943119326e-11 | 1.6295557943119345e-11 |
| 1 to 150 | 0.0 | 2.2996057560670281e-26 | 2.2996057560669792e-26 |
| mann_whitney, [1, 4, 6] and [2, 3, 5] | 0.9999999989999999 | 1 | 1.0 |
| 0 to 39 and 40 to 79 | 1.4432899320127035e-14 | 1.4350853063936743e-14 | 1.435085306393668e-14 |

SciPy: `wilcoxon(method='approx', correction=False)` and `mannwhitneyu(method='asymptotic')`, the methods that the crate documents.

## Notes

- Root causes in `src/stats.rs`: `erf` (`:1008`) is formula 7.1.26 of Abramowitz and Stegun, a polynomial whose stated error is 1.5e-7; and the tail is taken as `2.0 * (1.0 - normal_cdf(z))` (`:359`, `:923`), which leaves
  no digits once the distribution function rounds to 1. Other functions of the crate take the same `normal_cdf` (`:223`, `:730`, `:939`); they are not checked.
- Checklist step 2 (part 98 for `wilcoxon`, part 96 for `mannwhitneyu`): the routes of the two datasets, tested in `reference/tests/test_functions.py`.
- On `wilcoxon` (the 30 two-sided points whose method the function takes, tolerance 1e-13) 20 fail, all of the normal approximation, by up to 4.0e-3, and the 10 exact ones are right; on `mannwhitneyu` (the 65 two-sided points with the
  continuity correction) all 65 fail, by up to 1.0e-3. Lists `WILCOXON` and `MANN_WHITNEY` in `crates/check-statskit/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the same formulas in mpmath at 40 digits): seed 12020, 3,000 samples of 3 to 60 differences, half with ties: the 530 exact p-values are right and the 2,470 others wrong, by 1.3e-6 (median)
  for p above 0.001 and 4.3e-3 below 1e-9. Seed 12021, 3,000 pairs of samples of 3 to 40 values: all wrong, by the same amounts, up to 7.2e-3 at 7e-13.
- Gap-map rows `scipy.stats.wilcoxon` and `scipy.stats.mannwhitneyu`. No patch is written here; nothing was sent to the crate's authors.
