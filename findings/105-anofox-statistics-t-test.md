# 105: anofox-statistics t_test loses digits for large samples, the confidence limits most

- **Crate / version:** anofox-statistics 0.10.1 (`t_test`; the t tail and quantile come from statrs 0.18.0, `StudentsT::sf` and `inverse_cdf`)
- **Severity:** high (silently wrong confidence limits: up to 0.27% of the interval's half-width above about 1e6 degrees of freedom, 1e-5 from 1e5 on); low for t and p (up to 7e-10)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** Student and Welch tests, by degrees of freedom df. Limits: right to about 3e-12 up to df 2,400, off by up to
  2.5e-6 of the half-width from there to 1e5, 1.5e-5 at 1e5 to 6e5 and 2.7e-3 at 1e6 to 6e6. p: up to 2.5e-12 below df 1,000,
  2.8e-11 below 1e4, 7e-10 above. t: up to 1e-10.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{t_test, Alternative, TTestKind};

fn main() {
    // x: 0,1,...,9 repeated (n = 2000 k); y: same pattern + shift (n = 3000 k)
    for (k, shift) in [(1, 0.25), (1, 0.05), (10, 0.05), (100, 0.01)] {
        let x: Vec<f64> = (0..2000 * k).map(|i| (i % 10) as f64).collect();
        let y: Vec<f64> = (0..3000 * k).map(|i| (i % 10) as f64 + shift).collect();
        let r = t_test(&x, &y, TTestKind::Student, Alternative::TwoSided, 0.0, Some(0.95)).unwrap();
        let ci = r.conf_int.unwrap();
        println!("k {k}, shift {shift}: t = {:?}, df = {:?}, p = {:?}, ci = [{:?}, {:?}]",
                 r.statistic, r.df, r.p_value, ci.lower, ci.upper);
    }
}
```

Output:

```text
k 1, shift 0.25: t = -3.014510362774149, df = 4998.0, p = 0.0025868677010731844, ci = [-0.41258351321848125, -0.08741648678151875]
k 1, shift 0.05: t = -0.6029020725522573, df = 4998.0, p = 0.5466011921562182, ci = [-0.2125835132182679, 0.11258351321869459]
k 10, shift 0.05: t = -1.9068870396638333, df = 49998.0, p = 0.056540942464073235, ci = [-0.10139295310780683, 0.0013929531047856061]
k 100, shift 0.01: t = -1.2060429672055963, df = 499998.0, p = 0.22780149405963668, ci = [-0.02625002486634292, 0.006250024849963561]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `ttest_ind` |
|---|---|---|---|
| k 1, shift 0.25, p | 0.0025868677010731844 | 0.0025868677010770073 | 0.0025868677010770042 |
| k 1, shift 0.25, lower limit | -0.41258351321848125 | -0.41258351321857994 | -0.4125835132185799 |
| k 1, shift 0.05, t | -0.6029020725522573 | -0.6029020725548301 | -0.6029020725548276 |
| k 10, shift 0.05, upper limit | 0.0013929531047856061 | 0.0013929612054107226 | 0.0013929612054109433 |
| k 100, shift 0.01, p | 0.22780149405963668 | 0.22780149467425714 | 0.22780149467434177 |
| k 100, shift 0.01, lower limit | -0.02625002486634292 | -0.02625123469074377 | -0.026251234690741948 |
| k 100, shift 0.01, upper limit | 0.006250024849963561 | 0.00625123469074411 | 0.006251234690745927 |

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The sums of the samples are formed in twice the working precision (T. J. Dekker, Numer. Math. 18 (1971), 224-242), relative to the first value and in units of a power of two next to the largest distance from it (`src/utils/centered.rs`). The t tail is the one of the fix of [finding 088](088-anofox-statistics-correlation-p-value.md). The quantile behind the limits is Newton's method for the logarithm of the tail as a function of ln t, which is concave, from a start on one side of the root; near the middle it takes the area between -t and t instead (DLMF 8.17.8) (`src/utils/students_t.rs`). All points of `ttest_ind` and `ttest_ind_ci` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 1.5e-14, limits 2.0e-13).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route at 40 digits or more, limit 1e-12): seeds 13201 to 13203, 13212, 13222, 13225 and 13233, Student's, Welch's, paired and one-sample tests with every alternative, a shift, five levels and up to 12,000 values: of 667 two-sample and paired tests the release is wrong at 315; the fix at none of any seed (worst p 3.4e-13).

What changes for users: a t-test with an interval takes 2.1 instead of 1.6 microseconds for 10 values a sample, and 29 instead of 6.7 for 1,000. Every other test of the crate that used statrs's t distribution has the new one: `partial_cor`, `semi_partial_cor`, `pairwise_t_test`, `tost_*`, `yuen_test`, `brunner_munzel` and the forecast tests. On 1,500 random samples (seed 1 to 1,500 of a scratch program) their results move by at most 1e-9, the release's error.

## Notes

- Corrected from the draft (part 63b), which had looked at 7,000 degrees of freedom at most and rated the loss low (1.8e-11 in the limits).
- Root causes: `src/utils/math.rs:10` computes the mean with a naive `iter().sum()` (the t error); `ttest.rs:312` and
  `:320` call statrs 0.18.0 `StudentsT::sf`, whose `beta_reg` prefactor cancels for large df
  ([finding 010](010-statrs-students-t.md), same code in 0.18.0); `ttest.rs:348` calls `inverse_cdf`, which goes through
  `inv_beta_reg` ([finding 011](011-statrs-students-t-inverse-cdf.md)) and stops far from the quantile for large df.
- Checklist step 2 (part 98): `_mp_ttest_ind` in `reference/rsv_reference/functions.py` (t^2 and the degrees of freedom in exact fractions),
  tested in `reference/tests/test_functions.py` against uncentred power sums of the samples written out in full, the integral of the t
  density, the one-way analysis of variance (F = t^2) and a plain double evaluation that stays inside the tolerance at every
  scale and offset. The limits, `_mp_ttest_ind_ci`, are
  tested by the p-value they leave outside (mpmath's `betainc`).
- On `ttest_ind` 6 of 130 points fail this way, those of 4,998 and more degrees of freedom, by 1.4e-12 to 1.2e-11 in p (list `T_TEST_LONG`);
  on `ttest_ind_ci` 9 of 58, by 5.8e-13 to 1.8e-7, the most at df = 49,998 (list `T_TEST_LIMITS`), both in
  `crates/check-anofox-statistics/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9802, 1,500 pairs of patterns of 5 to 30 values repeated up to
  3,000 times, both tests: worst error of p by df 1.3e-12 (below 300), 2.5e-12 (to 1,000), 2.8e-11 (to 1e4), 6.2e-10 (to
  1e5), 7.0e-10 (to 1.8e5); of t 1.0e-10. Limits against SciPy's quantile (itself right on `t_ppf` there), seed 9809, 112 pairs of up to 6 million values: the ranges above.
- Gap-map row `scipy.stats.ttest_ind`.
- Nothing was sent to the crate's authors.
