# 186: anofox-statistics chisq_test loses digits of the statistic for large, nearly independent tables

- **Crate / version:** anofox-statistics 0.10.1 (`categorical::chisq_test`)
- **Severity:** low (inaccuracy: up to 1.2e-5 in a statistic near 0; the p-value stays right to 1e-11)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** tables with large counts whose |O - E| is small against E, such as two groups of millions with nearly the same rate.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::categorical::chisq_test;
fn main() {
    // Two groups with nearly the same rate.
    for t in [[100000, 900001, 100011, 899996], [10000000, 90000001, 10000011, 89999996], [99999999, 100000000, 100000000, 100000003]] {
        let r = chisq_test(&[t[..2].to_vec(), t[2..].to_vec()], false).unwrap();
        println!("{t:?}: statistic = {:?}, p = {:?}", r.statistic, r.p_value);
    }
}
```

Output:

```text
[100000, 900001, 100011, 899996]: statistic = 0.0006008557108711719, p = 0.9804439261561181
[10000000, 90000001, 10000011, 89999996]: statistic = 6.0088855715135735e-6, p = 0.9980441452756788
[99999999, 100000000, 100000000, 100000003]: statistic = 9.999999651976784e-9, p = 0.9999202115454411
```

## Expected

| Table | Crate (statistic, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| [[100000, 900001], [100011, 899996]] | 0.0006008557108711719, 0.9804439261561181 | 0.0006008557108722197, 0.980443926156101 | as the crate (also wrong) |
| [[10000000, 90000001], [10000011, 89999996]] | 6.0088855715135735e-6, 0.9980441452756788 | 6.008885570905539e-6, 0.9980441452757778 | as the crate (also wrong) |
| [[99999999, 100000000], [100000000, 100000003]] | 9.999999651976784e-9, 0.9999202115454411 | 9.99999955000001e-9, 0.999920211545848 | as the crate (also wrong) |

The second route is the determinant formula N (ad - bc)^2 / (R1 R2 C1 C2) in whole numbers.

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. O N - R C is formed in whole numbers of 128 bits. The p-value for one degree of freedom is twice the normal tail at the square root of the statistic, which keeps its digits for any statistic (and with them those of every other test with one degree of freedom). All points of `chi2_contingency_near` and `chi2_contingency_tiny` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 4.1e-16).

Off the grid: see [finding 120](120-anofox-statistics-chisq-yates.md). `chisq_test` takes 0.33 instead of 0.25 microseconds for a 2 x 2 table.

## Notes

- Root cause: `src/categorical/chisq.rs` rounds E before subtracting it, which costs 2^-53 E / |O - E|. The counts are whole numbers, so
  O N - R C can be formed exactly (in 128-bit integers for large counts) and divided at the end.
- Checklist step 2 (part 98): `_mp_chi2_contingency` in `reference/rsv_reference/functions.py` (the statistic in exact fractions, the p-value
  as the regularized incomplete gamma function), tested in `reference/tests/test_functions.py` against N (sum O^2 / (R C) - 1),
  the 2 x 2 determinant formula, closed forms of the p-value and a plain double evaluation that stays inside the tolerance.
- On `chi2_contingency_near` 10 of 16 points fail this way, by 2.7e-13 to 1.1e-10 in the statistic; list `CHISQ_NEAR` in
  `crates/check-anofox-statistics/src/expected.rs`. SciPy fails the same 10.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9806, 1,451 pairs of groups of 1e4 to 1e10 whose rates differ by up to 1,000 cases: the statistic is off by up to 3.8e-10 (groups up to 1e6),
  3.2e-8 (to 1e8) and 1.2e-5 (to 1e10), the p-value by at most 8.1e-12.
- **Statistics below 1e-15** (added in part 132): statrs 0.18.0 `ChiSquared::sf` returns 1 there, although the p-value for one degree of freedom is 1 - sqrt(2 x / pi). The table [[m, m + 1], [m + 1, m + 2]] with m = 100,000 gives p = 1, where mpmath gives 0.9999999873845267 and SciPy 0.9999999873845247 (reproduced in a fresh project). On `chi2_contingency_tiny`, such tables for
  m from 1e3 to 3e9, all 6 points fail, by 1.1e-10 to a factor of 18 in the statistic and up to 1.3e-8 in the p-value; list `CHISQ_TINY`. SciPy fails the same 6, in the statistic.
- Gap-map row `scipy.stats.chi2_contingency`.
- Nothing was sent to the crate's authors.
