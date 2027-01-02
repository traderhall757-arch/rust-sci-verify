# 119: anofox-statistics wilcoxon_signed_rank and mann_whitney_u normal-approximation p-values have about 10 digits

- **Crate / version:** anofox-statistics 0.10.1 (`wilcoxon_signed_rank` and, added in part 102, `mann_whitney_u`, both with `exact = false`; uses statrs 0.18.0)
- **Severity:** low (inaccuracy: up to 1.0e-10 relative)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** p-values from the normal approximation, with and without ties, zeros and the continuity correction. The rank sum and
  the exact p-value (up to n = 300, no ties) are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{wilcoxon_signed_rank, Alternative};
fn main() {
    // 20 positive differences, normal approximation (exact = false, no continuity correction):
    // V = 210, E = 105, sd = sqrt(717.5), z = 105 / sqrt(717.5)
    let x: Vec<f64> = (0..20).map(|i| i as f64 + 0.5).collect();
    let y = vec![0.0; 20];
    let r = wilcoxon_signed_rank(&x, &y, Alternative::TwoSided, false, false, None, None).unwrap();
    println!("V = {:?}, p = {:?}", r.statistic, r.p_value);
}
```

Output:

```text
V = 210.0, p = 8.857457688576418e-5
```

## Expected

| Input (20 positive differences, two-sided, no continuity correction) | Crate | mpmath (true value) | SciPy `wilcoxon(method='asymptotic')` |
|---|---|---|---|
| W+ | 210 | 210 | 210 (the one-sided tests' statistic) |
| p = erfc(z / sqrt 2), z = 105 / sqrt(717.5) | 8.857457688576418e-5 | 8.857457687863546e-5 | 8.857457687863547e-5 |

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The tail of the normal distribution is the patch's own now, for every test of the crate: the midpoint rule for an integral of erfc with the residue of its pole (C. Chiarella and A. Reichel, Math. Comp. 22 (1968), 137-143; D. B. Hunter and T. Regan, Math. Comp. 26 (1972), 539-541), right to 15 digits. statrs 0.18.0, from which the release takes it, has no release with a fix, so nothing else would have helped. All points of `wilcoxon` and `mannwhitneyu` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 2.8e-15).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route at 40 digits or more, limit 1e-12): seeds 13201 to 13203, 13213 and 13223: 32 of 50 and 22 of 47 wrong in the release in the last one, none in the fix in any (worst 6.4e-15). The speed is the same.

## Notes

- Root cause: `src/nonparametric/wilcoxon.rs:30` takes the tail from statrs 0.18.0 `Normal::sf`, which
  calls `erf::erfc`; its per-interval offsets are 10-digit decimals (for example 0.3440242112
  where the fit expects 0.3440242111682892), so erfc has about 10 correct digits. This is the
  statrs `erfc` problem of finding 004; finding 100 is the same cause in anofox-statistics `kendall`.
- Checklist step 2 (part 98): `_mp_wilcoxon` in `reference/rsv_reference/functions.py` (whole-number rank sums, erfc for the normal
  approximation), tested in `reference/tests/test_functions.py` against pair counting (Walsh averages), every sign pattern (exact
  distribution, mean and variance, with ties and zeros), mpmath's normal cdf, SciPy's documented example and a plain double evaluation.
- On `wilcoxon` 114 of the 180 approximate p-values the crate computes fail, by 1.1e-13 to 1.0e-10; all 54 exact ones pass. List `WILCOXON_NORMAL` in
  `crates/check-anofox-statistics/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9807, samples of 5 to 100 differences, a third without ties, a third with
  ties, a third with ties and zeros: 2,861 of 4,347 approximate p-values are off by more than 1e-13, the worst by 1.0e-10; all 658 exact
  p-values are right to 6.3e-15, and so is every rank sum.
- The draft's two "conventions", checked against `docs/conventions.md`: the crate documents its statistic as W+, R's V, which is another
  quantity than SciPy's min(W+, W-); the dataset holds both and the crate's W+ is right. With zeros it leaves them out and keeps
  the exact distribution of the rest, which is right too (SciPy does the same when asked for `method='exact'`). With every difference 0 its p = 1 is
  not a convention: [finding 184](184-anofox-statistics-undefined-tests.md).
- With `exact = true` and ties, or more than 300 differences, the crate uses the approximation, as documented; not covered.
- Gap-map row `scipy.stats.wilcoxon`.
- **`mann_whitney_u`** (added in part 102): the same cause. On `mannwhitneyu` 268 of the 390 approximate p-values fail, by up to 1.0e-10; all 105 exact ones and every U are right. List
  `MANN_WHITNEY` in `crates/check-anofox-statistics/src/expected.rs`. Example: 1.1, 2.2, ..., 8.8 against the same plus 6.15, two-sided with the continuity correction: 0.0027616044177136284, where
  mpmath gives 0.002761604417827476 and SciPy 0.002761604417827473 (reproduced in a fresh project). Off-grid (scratch scan, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route): seed 10226, 1,500 tests of two samples of 3 to 19 values, with and without ties: 1,106 p-values are off by more than the tolerance, none by more
  than 1.0e-10. The route `_mp_mannwhitneyu` is tested against counting, enumeration and a published example. Gap-map row `scipy.stats.mannwhitneyu`, where this crate is another full match.
- Nothing was sent to the crate's authors.
