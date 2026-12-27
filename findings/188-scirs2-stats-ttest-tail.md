# 188: scirs2-stats ttest_ind loses small p-values and gives 0 below about 1e-16

- **Crate / version:** scirs2-stats 0.6.6 (`ttest_ind`; without default features)
- **Severity:** high (silently wrong: 0 instead of 8e-23; 3 correct digits at 3e-15)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** two-sided and `Greater` tests with p below about 1e-4: the absolute error is about 1e-16, so the relative one about 1e-16 / p. From a few hundred degrees of
  freedom on p also loses digits as in findings 010 and 105. `Less` with a negative t is not affected by the first.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_stats::tests::ttest::{Alternative, ttest_ind};
fn main() {
    // x = 0, 1, ..., 9 three times against the same values moved by d.
    let x = Array1::from_iter((0..30).map(|i| f64::from(i % 10)));
    for d in [2.0, 5.0, 8.0, 12.0] {
        let y = &x + d;
        let two = ttest_ind(&y.view(), &x.view(), true, Alternative::TwoSided, "propagate").unwrap();
        let less = ttest_ind(&x.view(), &y.view(), true, Alternative::Less, "propagate").unwrap();
        let greater = ttest_ind(&y.view(), &x.view(), true, Alternative::Greater, "propagate").unwrap();
        println!("moved by {d}: t = {:?}, two-sided {:e}, less {:e}, greater {:e}", two.statistic, two.pvalue, less.pvalue, greater.pvalue);
    }
}
```

Output:

```text
moved by 2: t = 2.6514718611184676, two-sided 1.031662946985934e-2, less 5.15831473492962e-3, greater 5.15831473492967e-3
moved by 5: t = 6.628679652796169, two-sided 1.2288431383566945e-8, less 6.144215730439337e-9, greater 6.144215691783472e-9
moved by 8: t = 10.60588744447387, two-sided 3.3306690738754696e-15, less 1.6768183712756658e-15, greater 1.6653345369377348e-15
moved by 12: t = 15.908831166710804, two-sided 0e0, less 4.037990782818017e-23, greater 0e0
```

## Expected

| Moved by | Crate two-sided p | mpmath (true value) | SciPy |
|---|---|---|---|
| 5 | 1.2288431383566945e-8 | 1.2288431460877463e-8 | 1.2288431460877448e-8 |
| 8 | 3.3306690738754696e-15 | 3.3536367425510314e-15 | 3.3536367425510267e-15 |
| 12 | 0 | 8.075981565635235e-23 | 8.075981565635225e-23 |

By symmetry `Less` for the samples exchanged must give the same as `Greater`; the crate's do not (4.04e-23 and 0).

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The p-value is the upper tail of Student's t itself (`upper_tail`, added by the second
patch for [finding 302](302-scirs2-stats-student-t-cdf.md)), on the side that the alternative asks for. Fixed in full, `ttest_1samp`, `ttest_rel` and `ttest_ind_from_stats` included: checked as `scirs2_stats_fix::tests::ttest::ttest_ind`, `ttest_1samp` and `ttest_rel`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)): every point of `ttest_ind` (worst 1.5e-14) and of `ttest_1samp` (324 for each of the two functions, worst 6.9e-14, tolerance 5e-12) passes.

Off-grid (scratch scan, seed 12905): 800 pairs of samples with means up to 1,000 spreads apart: the release is wrong at 253, the fix at none (worst 1.1e-13).

## Notes

- Root cause: `src/tests/ttest.rs` computes `1 - t_dist.cdf(t)`, and the cdf rounds to 1. `StudentT::sf` in the same crate evaluates the tail directly. The loss
  for large samples is statrs's `beta_reg` ([finding 010](010-statrs-students-t.md)).
- Checklist step 2 (part 98): `_mp_ttest_ind` in `reference/rsv_reference/functions.py` (t^2 and the degrees of freedom in exact fractions),
  tested in `reference/tests/test_functions.py` against uncentred power sums of the samples written out in full, the integral of the t
  density, the one-way analysis of variance (F = t^2) and a plain double evaluation that stays inside the tolerance at every
  scale and offset.
- On `ttest_ind` 13 of 130 points fail this way: 6 with p from 1.3e-6 to 7.2e-43 and 7 with 454 and more degrees of freedom; list `TTEST_TAIL` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9802, 1,500 pairs of patterns of 5 to 30 values repeated up to 3,000 times, |t| mostly below 5: 562
  fail. anofox-statistics, which uses the survival function, keeps every small p-value there.
- Gap-map row `scipy.stats.ttest_ind`, where scirs2-stats is the other full match.
- **`ttest_1samp`** (checked in part 102) does the same: on its dataset 60 of 324 points fail, 42 two-sided and 18 `Greater`; list `TTEST_1SAMP`. Ten values around 10 against mu = 10.5, 11.5 and 13 give p = 1.1683873213375051e-5, 8.94271545703873e-10 and
  1.8189894035458565e-12, where mpmath gives 1.1683873213483993e-5, 8.942715524651368e-10 and 1.8189527003569621e-12 (SciPy agrees). Off-grid (scratch scan, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route): seed 10231, 900 samples of 2 to 30 values: 213 fail. Gap-map row
  `scipy.stats.ttest_1samp`, where scirs2-stats is another full match.
- **`ttest_rel`** (checked in part 129) fails at the same 60 points, with mu as the second sample; `tests::ttest_ind` and `tests::ttest_rel` at 13 and 42 two-sided ones (lists `TTEST_IND_TAIL`, `TTEST_REL_TAIL`), next to [finding 305](305-scirs2-stats-tests-module-ttest.md).
- Nothing was sent to the crate's authors.
