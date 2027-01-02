# 183: anofox-statistics t_test gives t = 0, p = 1 for very large values and t = inf, p = 0 for very small ones

- **Crate / version:** anofox-statistics 0.10.1 (`t_test`, Student and Welch)
- **Severity:** high (silently wrong: p = 1 or 0 where p = 0.017, beyond 1e153 or below 1e-157; in Welch's test p up to 2.2 times too large for spreads from 2e-81 to 6e-79); medium for Welch's test beyond that (NaN)
  **Kept high in part 124** (2026-12-26): 1e-80 is an ordinary size by the rule on extreme numbers ([README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** Student: spreads above about 1e153 (t = 0, p = 1), below about 1e-157 (t too large, then infinite with p = 0). Welch: spreads above about 1e77 or below about 2e-81
  (NaN for the degrees of freedom and p); between 2e-81 and 6e-79 the degrees of freedom and p are wrong without a sign of it.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{Alternative, TTestKind, t_test};
fn main() {
    // t does not change when both samples are multiplied by a constant.
    let (x, y) = ([1.0, 2.0, 3.0, 4.0, 5.0], [4.0, 6.0, 5.0, 8.0, 7.0]);
    for s in [1.0, 1e-90, 1e-160, 1e-200, 1e90, 1e160] {
        let (a, b) = (x.map(|v| v * s), y.map(|v| v * s));
        for kind in [TTestKind::Student, TTestKind::Welch] {
            let r = t_test(&a, &b, kind, Alternative::TwoSided, 0.0, None).unwrap();
            println!("times {s:e}, {kind:?}: t = {:?}, df = {:?}, p = {:?}", r.statistic, r.df, r.p_value);
        }
    }
}
```

Output:

```text
times 1e0, Student: t = -3.0, df = 8.0, p = 0.01707168123378279
times 1e0, Welch: t = -3.0, df = 8.0, p = 0.01707168123378279
times 1e-90, Student: t = -3.0, df = 8.0, p = 0.01707168123378279
times 1e-90, Welch: t = -3.0, df = NaN, p = NaN
times 1e-160, Student: t = -3.00001669936541, df = 8.0, p = 0.01707124674149508
times 1e-160, Welch: t = -3.00001669936541, df = NaN, p = NaN
times 1e-200, Student: t = -inf, df = 8.0, p = 0.0
times 1e-200, Welch: t = -inf, df = NaN, p = NaN
times 1e90, Student: t = -3.0, df = 8.0, p = 0.01707168123378279
times 1e90, Welch: t = -3.0000000000000004, df = NaN, p = NaN
times 1e160, Student: t = -0.0, df = 8.0, p = 1.0
times 1e160, Welch: t = -0.0, df = NaN, p = NaN
```

## Expected

| Samples times | Crate (t, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| 1e160, Student | -0, 1 | -3, 0.01707168123378265 | -0, 1 (also wrong) |
| 1e-200, Student | -inf, 0 | -3, 0.01707168123378265 | -inf, 0 (also wrong) |
| 1e-80, Welch | -3, 0.016994615953530277 (df 8.0317) | -3, 0.01707168123378265 (df 8) | -3, 0.016994615953530166 (also wrong) |
| 1e90, Welch | -3.0000000000000004, NaN | -3, 0.01707168123378265 | -3.0000000000000004, 0.20483276469913342 (also wrong) |

t does not change when both samples are multiplied by a constant. The second route is the plain double evaluation of the
dataset's tests, which divides the samples by a power of two first and is right at every scale.

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The sums of the samples are formed in twice the working precision (T. J. Dekker, Numer. Math. 18 (1971), 224-242), relative to the first value and in units of a power of two next to the largest distance from it (`src/utils/centered.rs`). So no square leaves the range of a double, and Welch's degrees of freedom come from the shares of the two samples in the squared error, which are at most 1. Values above 1e300 are taken a quarter as large first, because their differences could overflow. All points of `ttest_ind` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md)).

Off the grid: see [finding 105](105-anofox-statistics-t-test.md), whose scans hold sizes from 1e-290 to 1e290. For the one-sample and the paired test see [finding 334](334-anofox-statistics-t-test-one-sample.md).

## Notes

- Root cause: `src/utils/math.rs` squares the deviations as they are, so the variance is infinite above about 1e154 and 0 below about
  1e-162; `ttest.rs` (`welch_t_test`) squares the variances again for the degrees of freedom, which over- or underflows from
  1e77 and 1e-81. Scaling the samples first avoids both.
- Checklist step 2 (part 98): `_mp_ttest_ind` in `reference/rsv_reference/functions.py` (t^2 and the degrees of freedom in exact fractions),
  tested in `reference/tests/test_functions.py` against uncentred power sums of the samples written out in full, the integral of the t
  density, the one-way analysis of variance (F = t^2) and a plain double evaluation that stays inside the tolerance at every
  scale and offset.
- On `ttest_ind` 10 of 130 points fail this way: values times 1e-160, 1e-200, 1e160 and 1e200, Welch's test also at 1e-90 and 1e90; list
  `T_TEST_SIZE` in `crates/check-anofox-statistics/src/expected.rs`. SciPy fails the same 10.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9803, 1,000 pairs of size 10^U(-220, 220). Student: right (to 1e-9) from 1e-156.8 to 1e152.2; t infinite and p = 0 in 73 (below
  1e-161.9), t = 0 and p = 1 in 74 (above 1e153.8), 5 others off in between. Welch: right from 1e-77.5 to 1e77.4; NaN in 319 (below 1e-81.3, above 1e77.2), 1 other off.
- Added in part 124: between the sizes where Welch's test is right and where it gives NaN lies a window, spreads from about 2e-81 to 6e-79, in which the squared variances are subnormal and keep a few bits only. Scratch scan (not committed, rule 6; xorshift64, seed 12402): 20,000 pairs
  of 3 to 32 values, size 10^U(-82, -76), of which 4,635 of the 14,070 with a value have a p more than 1e-6 off, by up to 122% of it. mpmath computes the new row of the table with 50 and with 100 digits.
- Gap-map row `scipy.stats.ttest_ind`.
- Nothing was sent to the crate's authors.
