# 183: anofox-statistics t_test gives t = 0, p = 1 for very large values and t = inf, p = 0 for very small ones

- **Crate / version:** anofox-statistics 0.10.1 (`t_test`, Student and Welch)
- **Severity:** high (silently wrong: p = 1 or 0 where p = 0.017); medium for Welch's test (NaN)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** Student: spreads above about 1e153 (t = 0, p = 1), below about 1e-157 (t too large, then infinite with p = 0). Welch: spreads above about 1e77 or
  below about 1e-78 (NaN for the degrees of freedom and p).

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
| 1e90, Welch | -3.0000000000000004, NaN | -3, 0.01707168123378265 | -3.0000000000000004, 0.20483276469913342 (also wrong) |

t does not change when both samples are multiplied by a constant. The second route is the plain double evaluation of the
dataset's tests, which divides the samples by a power of two first and is right at every scale.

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
- Gap-map row `scipy.stats.ttest_ind`.
- No patch is written here; nothing was sent to the crate's authors.
