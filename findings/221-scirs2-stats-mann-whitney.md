# 221: scirs2-stats mann_whitney reports the wrong side, ignores ties and corrects in the wrong direction

- **Crate / version:** scirs2-stats 0.6.6 (`mann_whitney`; without default features)
- **Severity:** high (silently wrong: p = 0.0012 where 0.9988 is right, 0.055 instead of 0.030)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) One-sided tests where the first sample is the larger one (U1 above its mean): the p-value of the opposite side. (2) Any data with ties: the variance is not corrected, so p is too
  large. (3) Two-sided tests with the continuity correction: p is too small. Right: two-sided tests without ties and without the correction, and one-sided ones where the first sample is the smaller one.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::mann_whitney;
fn main() {
    let low = array![1.1, 2.2, 3.3, 4.4, 5.5, 6.6, 7.7, 8.8];
    let high = &low + 6.15; // clearly larger: U1 = 3 for `low` and 61 for `high`
    for (name, x, y) in [("low, high", &low, &high), ("high, low", &high, &low)] {
        for side in ["less", "greater", "two-sided"] {
            for correction in [false, true] {
                let (u, p) = mann_whitney(&x.view(), &y.view(), side, correction).unwrap();
                println!("{name}, {side}, correction {correction}: U = {u}, p = {p:?}");
            }
        }
    }
    let (x, y) = (array![1.0, 1.0, 1.0, 2.0, 2.0, 2.0], array![2.0, 2.0, 2.0, 3.0, 3.0, 2.0]);
    println!("ties: {:?}", mann_whitney(&x.view(), &y.view(), "two-sided", false).unwrap());
}
```

Output:

```text
low, high, less, correction false: U = 3, p = 0.0011610472579390064
low, high, less, correction true: U = 3, p = 0.0013808022089137385
low, high, greater, correction false: U = 3, p = 0.998838952742061
low, high, greater, correction true: U = 3, p = 0.9990262362070267
low, high, two-sided, correction false: U = 3, p = 0.002322094515878013
low, high, two-sided, correction true: U = 3, p = 0.0019475275859466685
high, low, less, correction false: U = 3, p = 0.0011610472579390064
high, low, less, correction true: U = 3, p = 0.0009737637929733342
high, low, greater, correction false: U = 3, p = 0.998838952742061
high, low, greater, correction true: U = 3, p = 0.9986191977910862
high, low, two-sided, correction false: U = 3, p = 0.002322094515878013
high, low, two-sided, correction true: U = 3, p = 0.0019475275859466685
ties: (6.0, 0.05466393589167516)
```

## Expected

`low` is 1.1, 2.2, ..., 8.8 and `high` is the same plus 6.15. "less" asks whether the first sample is smaller.

| Input | Crate p | mpmath (true value) | SciPy `mannwhitneyu(method='asymptotic')` |
|---|---|---|---|
| (low, high), less, no correction | 0.0011610472579390064 | 0.0011610472579390062 | 0.0011610472579390045 |
| (high, low), less, no correction | 0.0011610472579390064 | 0.998838952742061 | 0.998838952742061 |
| (high, low), greater, no correction | 0.998838952742061 | 0.0011610472579390062 | 0.0011610472579390045 |
| (high, low), greater, correction | 0.9986191977910862 | 0.0013808022089137383 | 0.0013808022089137366 |
| (low, high), two-sided, correction | 0.0019475275859466685 | 0.002761604417827476 | 0.002761604417827473 |
| ties: [1, 1, 1, 2, 2, 2] and [2, 2, 2, 3, 3, 2], two-sided | 0.05466393589167516 | 0.03027985206256166 | 0.03027985206256167 |

With ties the mistake crosses the usual 5% line. The crate's U is the smaller of U1 and U2 (3 here), which is a convention; its p-value does not use which one it was.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The normal approximation is taken from U1, with the
variance for ties (Lehmann 1975, eq. 1.45) and the correction against the alternative; the returned U is still the smaller of U1 and U2. Fixed in full: checked as `scirs2_stats_fix::tests::nonparametric::mann_whitney` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 390 points pass, worst 1.9e-15.

Off-grid (scratch scan, seed 12905): 2,400 pairs of samples, with ties, of any size, all alternatives, with and without the correction: the release is wrong at 1,777, the fix at none (worst 1.5e-15). `mann_whitney_u`, the crate's other version, shares the code now ([finding 307](307-scirs2-stats-mann-whitney-u.md)).

## Notes

- Root cause: `src/tests/nonparametric.rs`. (1) The one-sided z is taken from u = min(U1, U2), whichever sample it belongs to, so "less" always gets the small p-value and "greater" the large one. (2) The loop that collects the tie groups is guarded by `if i < n` (line 321), where i is left over from the ranking loop above it and already equals n, so the tie term stays 0. (3) The two-sided z is (u - 1/2 - mean) / sd with u below the mean, which moves it away from 0; the correction must move it towards 0.
- Checklist step 2: `_mp_mannwhitneyu` in `reference/rsv_reference/functions.py` (exact rank sums, erfc for the normal approximation), tested in `reference/tests/test_functions.py` against counting, full enumeration, a published example and mpmath's normal cdf.
- On `mannwhitneyu` 268 of the 390 normal-approximation points fail: 90 with ties, 128 on the wrong side and 50 by the correction; lists `MANN_WHITNEY_TIES`, `MANN_WHITNEY_SIDE` and `MANN_WHITNEY_CONTINUITY` in `crates/check-scirs2-stats/src/expected.rs`. The crate has no exact p-value, so the dataset's exact points do not apply.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10226, 1,500 tests of two samples, with and without ties, all three sides, with and without the correction: 1,050 p-values are wrong.
- Gap-map row `scipy.stats.mannwhitneyu`, where scirs2-stats is one of the other full matches. anofox-statistics' `mann_whitney_u` has the right side, ties and correction, and about 10 digits (finding 119).
- Nothing was sent to the crate's authors.
