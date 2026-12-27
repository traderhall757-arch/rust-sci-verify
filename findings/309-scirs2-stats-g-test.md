# 309: scirs2-stats chi2_contingency ignores the correction in the G-test and loses digits near independence

- **Crate / version:** scirs2-stats 0.6.6 (`contingency::chi2_contingency` with `lambda_ = "log-likelihood"`; without default features)
- **Severity:** high (silently wrong: p = 0.42 instead of 0.62, 0.98 instead of 1); the loss of digits alone would be low
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) Every G-test of a 2 x 2 table with `correction = true`: the result is that without it, while Pearson's statistic is corrected. (2) Large counts close to independence: the relative error of G
  is about 1e-16 N / G, 7e-4 for the last table here.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::contingency::chi2_contingency;
fn main() {
    let small = array![[8.0, 12.0], [12.0, 11.0]];
    let equal = array![[7.0, 8.0], [8.0, 9.0]];
    let large = array![[1e7, 90_000_001.0], [10_000_011.0, 89_999_996.0]];
    for (name, table) in [("small", small), ("equal", equal), ("large", large)] {
        for correction in [false, true] {
            let g = chi2_contingency(&table.view(), correction, Some("log-likelihood")).unwrap();
            let x = chi2_contingency(&table.view(), correction, None).unwrap();
            println!("{name}, correction {correction}: G = {:?}, p = {:?} (Pearson's: {:?}, {:?})", g.0, g.1, x.0, x.1);
        }
    }
}
```

Output:

```text
small, correction false: G = 0.6394400581108575, p = 0.42391363297498263 (Pearson's: 0.6372778827977321, 0.42469823755942393)
small, correction true: G = 0.6394400581108575, p = 0.42391363297498263 (Pearson's: 0.24187500000000034, 0.6228551587974698)
equal, correction false: G = 0.0004921298082846484, p = 0.982301181459165 (Pearson's: 0.0004921184159938486, 0.9823013862813254)
equal, correction true: G = 0.0004921298082846484, p = 0.982301181459165 (Pearson's: 0.0, 1.0)
large, correction false: G = 6.004444328411296e-6, p = 0.998044868206284 (Pearson's: 6.0088855715135735e-6, 0.9980441452756788)
large, correction true: G = 6.004444328411296e-6, p = 0.998044868206284 (Pearson's: 4.908886148121457e-6, 0.9982322079113696)
```

## Expected

| Table | Correction | Crate (G, p) | mpmath (true value) | SciPy |
|---|---|---|---|---|
| [[8, 12], [12, 11]] | yes | 0.6394400581108575, 0.42391363297498263 | 0.2422304197570228, 0.622599808943782 | 0.2422304197570182, 0.6225998089437852 |
| [[7, 8], [8, 9]] | yes | 0.0004921298082846484, 0.982301181459165 | 0, 1 | 0, 1 |
| [[1e7, 90000001], [10000011, 89999996]] | no | 6.004444328411296e-6, 0.998044868206284 | 6.008885570905838e-6, 0.9980441452757777 | the same as the crate (also wrong) |
| the same | yes | 6.004444328411296e-6, 0.998044868206284 | 4.908886147572091e-6, 0.9982322079114685 | 4.904444935505126e-6, 0.9982330077775756 (also wrong) |

Yates' correction moves every observed count by 1/2 towards the expected one, at most onto it; SciPy applies it to this statistic too.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The statistic is
2 sum E ((1 + d) ln(1 + d) - d) with d = (O - E) / E from O N - R C, which is exact for counts; no term is negative, and close to 0 the terms come from their series. The correction is applied first. Fixed in full: checked as
`scirs2_stats_fix::contingency::chi2_contingency (G-test)` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 79 points of the new dataset `chi2_contingency_g` pass (56 failed), worst 1.2e-14 (tolerance 5e-13).

Off-grid (scratch scan, seed 12905): 2,400 tables, a quarter each of ordinary counts, close to independence, far from it and with fractions: the release is wrong at 1,916, the fix at none (worst 3.2e-13).

## Notes

- Root cause: `src/contingency/mod.rs` computes sum O ln(O / E) and does not look at `correction` in that branch. The terms of the sum have the size of O - E and cancel down to (O - E)^2 / E.
- Checklist step 2: `_mp_chi2_contingency_g` in `reference/rsv_reference/functions.py` (exact fractions, logarithms with 150 more bits), tested in `reference/tests/test_functions.py` against
  the entropies of the counts and the sums, closed forms of the p-value and a plain double evaluation that stays inside the tolerance.
- List `G_TEST` in `crates/check-scirs2-stats/src/expected.rs`: 39 points, 22 of them with the correction. Of the other 17 points 13 have the right statistic and a wrong p-value ([finding 187](187-scirs2-stats-chi-square-cdf.md)) and 4 an empty
  row or column ([finding 190](190-scirs2-stats-undefined-tests.md)). SciPy fails 26 points by the loss of digits.
- Nothing was sent to the crate's authors.
