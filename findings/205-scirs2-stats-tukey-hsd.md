# 205: scirs2-stats tukey_hsd p-values are meaningless: 0 for small samples, rising with the difference for larger ones

- **Crate / version:** scirs2-stats 0.6.6 (`tests::anova::tukey_hsd`, also `scirs2_stats::tukey_hsd`; without default features)
- **Severity:** high (silently wrong for every input: equal groups get p = 0, and a difference with a true p of 3.4e-11 gets p = 0.67)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every input. With up to 10 error degrees of freedom p is always 0. Above that p grows with the difference, towards 1 - 10 / df, so it never falls below 0.068 there. The `significant` flag is a separate
  calculation with critical values that are too small: at alpha = 0.05 it calls differences significant that are not (53 of 749 random pairs). More than 6 groups, or an alpha not near 0.05 or 0.01, is an error, as the source says.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
// && cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::tests::anova::tukey_hsd;
fn main() {
    // Three groups of 11 values: means 0, d / 2 and d, standard error 1, 30 error degrees of freedom,
    // so the statistic of the first and last group is q = d.
    let a = 55f64.sqrt();
    let base = array![-a, a, 0., 0., 0., 0., 0., 0., 0., 0., 0.];
    for d in [0.0, 1.0, 3.0, 3.2, 3.5, 5.0, 15.0] {
        let (b, c) = (&base + d / 2.0, &base + d);
        let r = tukey_hsd(&[&base.view(), &b.view(), &c.view()], 0.05).unwrap();
        println!("df 30, q = {d}: p = {:?}, significant at 0.05: {}", r[1].3, r[1].4);
    }
    // Two groups of 3 equal means, 4 error degrees of freedom.
    let (x, y) = (array![1.0, 2.0, 3.0], array![1.0, 2.0, 3.0]);
    let r = tukey_hsd(&[&x.view(), &y.view()], 0.05).unwrap();
    println!("df 4, equal groups: p = {:?}, significant at 0.05: {}", r[0].3, r[0].4);
    // The crate's own documentation example.
    let g1 = array![85.0, 82.0, 78.0, 88.0, 91.0];
    let g2 = array![76.0, 80.0, 82.0, 84.0, 79.0];
    let g3 = array![91.0, 89.0, 93.0, 87.0, 90.0];
    for (i, j, diff, p, s) in tukey_hsd(&[&g1.view(), &g2.view(), &g3.view()], 0.05).unwrap() {
        println!("example {i} {j}: difference {diff:.2}, p = {p:?}, significant: {s}");
    }
}
```

Output:

```text
df 30, q = 0: p = 0.6250000000000001, significant at 0.05: false
df 30, q = 1: p = 0.6624714183999909, significant at 0.05: false
df 30, q = 3: p = 0.6666663629625508, significant at 0.05: false
df 30, q = 3.2: p = 0.6666665879735758, significant at 0.05: true
df 30, q = 3.5: p = 0.6666666576472854, significant at 0.05: true
df 30, q = 5: p = 0.6666666666666531, significant at 0.05: true
df 30, q = 15: p = 0.6666666666666667, significant at 0.05: true
df 4, equal groups: p = 0.0, significant at 0.05: false
example 0 1: difference 4.60, p = 0.16666642708950716, significant: false
example 0 2: difference 5.20, p = 0.1666666453358782, significant: true
example 1 2: difference 9.80, p = 0.16666666666666663, significant: true
```

## Expected

| Input | Crate p | mpmath (true value) | SciPy |
|---|---|---|---|
| k = 3, df = 30, q = 0 | 0.6250000000000001 | 1 | 1.0 |
| k = 3, df = 30, q = 1 | 0.6624714183999909 | 0.7611959232709279 | 0.7611959232709279 |
| k = 3, df = 30, q = 3.5 | 0.6666666576472854 | 0.048960396192541424 | 0.048960396192541444 |
| k = 3, df = 30, q = 5 | 0.6666666666666531 | 0.003734003867074399 | 0.0037340038670741205 |
| k = 3, df = 30, q = 15 | 0.6666666666666667 | 3.3973019199034097e-11 | 3.397293557583225e-11 |
| documentation example, groups 0 and 2 | 0.1666666453358782, "significant" | 0.10187 | 0.10187069 |
| documentation example, groups 1 and 2 | 0.16666666666666663 | 0.0029945 | 0.00299452 |

The 5% critical value for 3 groups and 30 degrees of freedom is 3.4864 (printed tables: 3.49); the crate uses 3.08.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The p-value is the upper tail of the studentized range
distribution, integrated from its definition with the trapezoidal rule in both variables, for any number of groups; a difference is significant if its p-value is below `alpha`, which may be any level between 0 and 1. Groups of different sizes keep Kramer's standard error. Fixed in full:
checked as `scirs2_stats_fix::tests::anova::tukey_hsd` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)): all 330 points that a test of 2 to 20 groups can have pass, the p-values (worst 3.0e-14, tolerance 4e-13) and the verdicts at 5%. The old formula's limit of six groups and two levels is gone.

Off-grid (scratch scan, seed 12905): 200 tests of 2 to 40 groups of different sizes, some far from 0 or of any size 10^U(-300, 290): the p-values are within 1.4e-14, every one of the release's tests is wrong. For two groups the p-value is that of Student's t at q / sqrt(2), checked for q from 1e-8 to 1e200.
A p-value costs about 0.1 ms, where the formula cost 0.2 microseconds.

## Notes

- Root cause of the p-value: `src/tests/anova.rs`, `calculate_studentized_range_p_value`, "a very rough approximation for educational purposes" according to its own comment, which the function's public documentation does not repeat. It does not use the studentized
  range at all: with z = q / (0.7 + 0.1 k) and Q the normal upper tail it takes p = 1 - Q(z) / 2, which rises with z instead of falling, then 1 - (1 - p)^(k-1), and multiplies by 1 - 10 / df, clamped to [0, 1]: 0 for df <= 10. The leads for a fix are the double integral of finding 122
  or, for two groups, Student's t.
- Root cause of the flag: `calculate_studentized_range_critical_value` holds two small tables whose rows do not match their labels. The row for df <= 10 (2.77, 3.31, 3.63, 3.86, 4.03) is the one for infinitely many degrees of freedom (the true values for df = 10 are 3.15, 3.88, 4.33, 4.65, 4.91),
  and the rows below it go on falling to 2.33, less than any true 5% value. The same row serves every df below 10, where the true value for 2 groups reaches 17.97. A flag that is right for alpha = 0.05 cannot be expected from it. **The flag has a check of its own since part 102:** on the same 180 points it is wrong at 14, every time "significant" where the true p is above 0.05; list `TUKEY_FLAG`.
- Checklist step 2 (part 100): `_mp_studentized_range_sf` in `reference/rsv_reference/functions.py`, tested as finding 122 describes. SciPy agrees at every row of the table except in the far tail (2.5e-6 off at q = 15), where the closed-form and single-integral tests cover the route.
- On `studentized_range_sf`, 180 points can be posed as a test of k <= 6 groups of equal size (df a multiple of k, up to 1000); all 180 fail: list `TUKEY_HSD` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(10004)`): 150 tests of 2, 3 or 5 groups of 3 to 15 normal values with means uniform in [0, 2.5] and standard deviation 1, 749 pairs, the reference computed from the exact data at 30 digits: all 749 p-values are wrong. The 95 with
  df <= 10 are all 0; the others lie between 0.159 and 0.857, and all 101 pairs with a true p below 0.01 get more than 0.05. The flag is wrong for 53 pairs, every time "significant" where the true p is above 0.05.
- `one_way_anova` in the same file, which `tukey_hsd` calls for the mean square error, is not checked here.
- Gap map: named in `docs/gap-map/rust-match.csv` as a partial match of `scipy.stats.studentized_range.sf`; `scipy.stats.tukey_hsd` itself has one user in the corpus and no scored row.
- Nothing was sent to the crate's authors.
