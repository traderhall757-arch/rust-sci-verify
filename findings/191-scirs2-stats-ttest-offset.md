# 191: scirs2-stats ttest_ind loses digits for samples far from 0

- **Crate / version:** scirs2-stats 0.6.6 (`ttest_ind`; without default features)
- **Severity:** high (silent: a relative error in p of up to 2.7e-6 at 1e8, 3% at 1e12 times the spread); below 1e4 at most 1e-10
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** data far from 0 compared with their spread, for example times since 1970 or temperatures in kelvin that differ by little.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::tests::ttest::{Alternative, ttest_ind};
fn main() {
    // Eighths, so that adding a whole number is exact and t is the same at every offset.
    let x = array![0.125, 0.5, 0.25, 0.875, 0.375];
    let y = array![0.625, 1.0, 0.875, 0.75, 1.25, 1.375, 0.5];
    for a in [0.0, 1e4, 1e8, 1e12] {
        let r = ttest_ind(&(&x + a).view(), &(&y + a).view(), false, Alternative::TwoSided, "propagate").unwrap();
        println!("plus {a:e}: t = {:?}, p = {:?}", r.statistic, r.pvalue);
    }
}
```

Output:

```text
plus 0e0: t = -2.748456414210118, p = 0.02179994464395918
plus 1e4: t = -2.7484564142112946, p = 0.021799944643916547
plus 1e8: t = -2.748456419028376, p = 0.02179994446915079
plus 1e12: t = -2.7484761034947485, p = 0.021799230347365972
```

## Expected

| Samples plus | Crate (t, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| 0 | -2.748456414210118, 0.02179994464395918 | -2.7484564142101187, 0.02179994464395909 | the same to 15 digits |
| 1e8 | -2.748456419028376, 0.02179994446915079 | -2.7484564142101187, 0.02179994464395909 | -2.748456419028376, 0.02179994446915146 (also wrong) |
| 1e12 | -2.7484761034947485, 0.021799230347365972 | -2.7484564142101187, 0.02179994464395909 | -2.748476103494748, 0.02179923034736673 (also wrong) |

The samples' doubles are exact at every offset, so t is the same. The second route is the plain double evaluation of the dataset's tests, which
subtracts a common value first and is right at every offset.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The difference of the means is formed from the deviations from the two first values and the exact difference of those,
in twice the working precision. Fixed in full: checked as `scirs2_stats_fix::tests::ttest::ttest_ind` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 24 points of `ttest_ind_offset` pass, worst 9.9e-15. `ttest_1samp` and `ttest_rel` had the same fault; the latter now takes the differences of the pairs without rounding them.

Off-grid (scratch scan, seed 12905), samples moved by 10^U(0, 15): the release is wrong at 654 of 800 `ttest_ind`, 621 of 800 `ttest_1samp` and 23 of 400 `ttest_rel` results, the fix at none (worst 2.1e-14).

## Notes

- Root cause: as in [finding 185](185-anofox-statistics-t-test-offset.md): `src/tests/ttest.rs` subtracts two rounded means (such data are judged strictly: owner, 2026-12-24,
  question 7 in `docs/status.md`).
- Checklist step 2 (part 98): `_mp_ttest_ind` in `reference/rsv_reference/functions.py` (t^2 and the degrees of freedom in exact fractions),
  tested in `reference/tests/test_functions.py` against uncentred power sums of the samples written out in full, the integral of the t
  density, the one-way analysis of variance (F = t^2) and a plain double evaluation that stays inside the tolerance at every
  scale and offset.
- On `ttest_ind_offset` all 24 points fail, by 2.0e-12 to 2.5e-7 where p is above 1e-6; below, the loss of [finding 188](188-scirs2-stats-ttest-tail.md) comes on top. List `TTEST_OFFSET` in
  `crates/check-scirs2-stats/src/expected.rs`. SciPy fails 22.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9804, 1,500 pairs of 5 to 40 values moved by 10^U(0, 15): 1,194 fail, with the same worst errors by offset as finding 185.
- Gap-map row `scipy.stats.ttest_ind`, where scirs2-stats is the other full match.
- Nothing was sent to the crate's authors.
