# 193: scirs2-stats wilcoxon ignores ties, and its pratt method counts zeros as positive

- **Crate / version:** scirs2-stats 0.6.6 (`wilcoxon`, re-exported from `tests::nonparametric`; without default features)
- **Severity:** high (silently wrong p-values: 0.023 instead of 0.017 with ties, 0.012 instead of 0.016 with `pratt`)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every sample with tied |differences| (ratings, counts, rounded measurements): p is too large, by a median of 12 to 15% and up to 6 times. With `zero_method = "pratt"` and zeros in the
  data every p-value is wrong, too small in most, and sometimes the statistic too. Samples without ties are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::wilcoxon;
fn main() {
    // Answers on a scale from -2 to 2: ties and zeros.
    let d = array![1.0, 1.0, 2.0, 0.0, 1.0, -1.0, 2.0, 1.0, 0.0, 1.0, -1.0, 2.0, 1.0, 0.0, 1.0];
    let zeros = Array1::zeros(d.len());
    for zero_method in ["wilcox", "pratt"] {
        let (w, p) = wilcoxon(&d.view(), &zeros.view(), zero_method, false).unwrap();
        println!("{zero_method}: W = {w:?}, p = {p:?}");
    }
}
```

Output:

```text
wilcox: W = 10.0, p = 0.02290909935435661
pratt: W = 16.0, p = 0.012453304046185144
```

## Expected

| Method | Crate (min(W+, W-), p) | mpmath (true value) | SciPy `wilcoxon(method='asymptotic', correction=False)` |
|---|---|---|---|
| wilcox | 10, 0.02290909935435661 | 10, 0.016762336177186515 | 10, 0.0167623361771865 |
| pratt | 16, 0.012453304046185144 | 16, 0.016240629723005013 | 16, 0.016240629723004985 |

With ties the variance of W+ is (n (n + 1)(2n + 1) - sum(t^3 - t) / 2) / 24, t the sizes of the tied groups. Pratt's method ranks the zeros, then leaves their ranks out of
both sums, the mean and the variance (Pratt 1959, Cureton 1967).

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The variance has the term for ties (Lehmann 1975, section 3.2), and with `pratt` the
mean and the variance leave the zeros' ranks out (Cureton 1967). Fixed in full: checked as `scirs2_stats_fix::tests::nonparametric::wilcoxon` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 76 points pass, worst 2.4e-15.

Off-grid (scratch scan, seed 12905): 600 samples of whole numbers from -5 to 5, with both treatments of zeros, with and without the correction: the release is wrong at 545, the fix at none (worst 6.8e-16).

## Notes

- Root causes in `src/tests/nonparametric.rs`: `w_sd` is the formula without ties. With `pratt` the zeros stay in the list, `diff_.is_sign_positive()` is true for 0.0, so their ranks go to W+,
  and mean and variance count them as ordinary differences. The crate's other function, `wilcoxon_signed_rank`, does correct for ties
  (but see findings [194](194-scirs2-stats-wilcoxon-continuity.md) and [195](195-scirs2-stats-wilcoxon-small-differences.md)).
- Checklist step 2 (part 98): `_mp_wilcoxon` in `reference/rsv_reference/functions.py` (whole-number rank sums, erfc for the normal
  approximation), tested in `reference/tests/test_functions.py` against pair counting (Walsh averages), every sign pattern (exact
  distribution, mean and variance, with ties and zeros), mpmath's normal cdf, SciPy's documented example and a plain double evaluation.
- On `wilcoxon` all 36 two-sided points with ties or with `pratt` fail, by 0.6% to 34% in p, 2 of them in the statistic (37 instead of 31); list `WILCOXON_TIES` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9807, samples of 5 to 100 differences: with ties and `wilcox` 977 of 985 p-values are wrong, all too large, 13 on the
  other side of 0.05; with `pratt` all 334, 41 on the other side of 0.05, and the statistic in 63.
- Gap-map row `scipy.stats.wilcoxon`, where scirs2-stats is another full match.
- Nothing was sent to the crate's authors.
