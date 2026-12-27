# 189: scirs2-stats ttest_ind gives t = 0, p = 1 for very large values and t = inf, p = 0 for very small ones

- **Crate / version:** scirs2-stats 0.6.6 (`ttest_ind`; without default features)
- **Severity:** high (silently wrong: p = 1 or 0 where p = 0.017, beyond 1e153 or below 1e-157; in Welch's test p up to 2.2 times too large for spreads from 2e-81 to 6e-79); medium for Welch's test beyond that (an error)
  **Kept high in part 124** (2026-12-26): 1e-80 is an ordinary size by the rule on extreme numbers ([README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** pooled variance: spreads above about 1e153 (t = 0, p = 1), below about 1e-157 (t too large, then infinite with p = 0). Welch: spreads above about 1e77 or below about 2e-81
  (an error); between 2e-81 and 6e-79 the degrees of freedom and p are wrong without a sign of it.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::tests::ttest::{Alternative, ttest_ind};
fn main() {
    // t does not change when both samples are multiplied by a constant.
    let (x, y) = (array![1.0, 2.0, 3.0, 4.0, 5.0], array![4.0, 6.0, 5.0, 8.0, 7.0]);
    for s in [1.0, 1e-90, 1e-160, 1e-200, 1e90, 1e160] {
        for equal_var in [true, false] {
            match ttest_ind(&(&x * s).view(), &(&y * s).view(), equal_var, Alternative::TwoSided, "propagate") {
                Ok(r) => println!("times {s:e}, equal_var {equal_var}: t = {:?}, p = {:?}", r.statistic, r.pvalue),
                Err(e) => println!("times {s:e}, equal_var {equal_var}: {}", e.to_string().lines().next().unwrap()),
            }
        }
    }
}
```

Output:

```text
times 1e0, equal_var true: t = -3.0, p = 0.017071681233782776
times 1e0, equal_var false: t = -3.0, p = 0.017071681233782776
times 1e-90, equal_var true: t = -3.0, p = 0.017071681233782776
times 1e-90, equal_var false: Computation error: Failed to create Student's t distribution
times 1e-160, equal_var true: t = -3.00001669936541, p = 0.017071246741495072
times 1e-160, equal_var false: Computation error: Failed to create Student's t distribution
times 1e-200, equal_var true: t = -inf, p = 0.0
times 1e-200, equal_var false: Computation error: Failed to create Student's t distribution
times 1e90, equal_var true: t = -3.0, p = 0.017071681233782776
times 1e90, equal_var false: Computation error: Failed to create Student's t distribution
times 1e160, equal_var true: t = -0.0, p = 1.0
times 1e160, equal_var false: Computation error: Failed to create Student's t distribution
```

## Expected

| Samples times | Crate (t, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| 1e160, pooled | -0, 1 | -3, 0.01707168123378265 | -0, 1 (also wrong) |
| 1e-200, pooled | -inf, 0 | -3, 0.01707168123378265 | -inf, 0 (also wrong) |
| 1e-80, Welch | -3, 0.016994615953530356 (df 8.0317) | -3, 0.01707168123378265 (df 8) | -3, 0.016994615953530166 (also wrong) |
| 1e90, Welch | error | -3, 0.01707168123378265 | -3.0000000000000004, 0.20483276469913342 (also wrong) |

t does not change when both samples are multiplied by a constant. The second route is the plain double evaluation of the
dataset's tests, which divides the samples by a power of two first and is right at every scale.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The sums are formed relative to the first value and to a power of
two next to the largest deviation, Welch's degrees of freedom from the two variances' shares of their sum, and `ttest_ind_from_stats` scales the standard deviations. Fixed in full for `ttest_ind`, `ttest_1samp`, `ttest_rel` and
`ttest_ind_from_stats`, which had the same fault: checked as `scirs2_stats_fix::tests::ttest::ttest_ind` and, from the means and standard deviations, `ttest_ind_from_stats` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), every point passes, worst 1.5e-14 and 3.2e-14.

Off-grid (scratch scan, seed 12905), numbers of wrong results of the release; the fix has none, worst 2.8e-14:

| Samples | `ttest_ind` | `ttest_1samp` | `ttest_rel` | `ttest_ind_from_stats` |
|---|---|---|---|---|
| both of one size, 10^U(-300, 300) | 494 of 800 | 478 of 800 | 200 of 400 | 565 of 800 |
| x and y each of its own size | 478 of 800 | | 195 of 400 | 594 of 800 |
| each of its own size, 1e-90 to 1e-70 | 158 of 800 | | | |

## Notes

- Root cause: as in [finding 183](183-anofox-statistics-t-test-size.md): `src/descriptive.rs` squares the deviations as they are and `src/tests/ttest.rs` squares
  the variances again for Welch's degrees of freedom. These become NaN, which the distribution's constructor refuses.
- Checklist step 2 (part 98): `_mp_ttest_ind` in `reference/rsv_reference/functions.py` (t^2 and the degrees of freedom in exact fractions),
  tested in `reference/tests/test_functions.py` against uncentred power sums of the samples written out in full, the integral of the t
  density, the one-way analysis of variance (F = t^2) and a plain double evaluation that stays inside the tolerance at every
  scale and offset.
- On `ttest_ind` 10 of 130 points fail this way, the same as for anofox-statistics and SciPy; list `TTEST_SIZE` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9803, 1,000 pairs of size 10^U(-220, 220): the same counts and limits as finding 183, with an error where that crate gives NaN.
- Added in part 124: between the sizes where Welch's test is right and where it gives an error lies a window, spreads from about 2e-81 to 6e-79, in which the squared variances are subnormal and keep a few bits only. Scratch scan (not committed, rule 6; xorshift64, seed 12402): 20,000 pairs
  of 3 to 32 values, size 10^U(-82, -76), run with anofox-statistics, which computes the same way (finding 183): 4,635 of the 14,070 with a value have a p more than 1e-6 off, by up to 122% of it. In a scan with this crate (splitmix64, seed 12401, sizes 10^U(-149, 149)) 79 p-values or statistics are, by up to 28%. mpmath computes the new row of the table with 50 and with 100 digits.
- Gap-map row `scipy.stats.ttest_ind`, where scirs2-stats is the other full match.
- Nothing was sent to the crate's authors.
