# 194: scirs2-stats applies the continuity correction of the signed-rank test in the wrong direction

- **Crate / version:** scirs2-stats 0.6.6 (`wilcoxon_signed_rank`, one-sided and two-sided; `wilcoxon` two-sided; without default features)
- **Severity:** high (silently wrong: one-sided p-values too small, 0.033 instead of 0.042; 0.79 instead of 1 when W+ = W-)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** `wilcoxon_signed_rank` with `correction = true`: every one-sided p-value is too small (up to 71%), so the test finds more than there is. Both functions with the correction and W+ = W-: a two-sided p
  below 1.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::{wilcoxon, wilcoxon_signed_rank};
fn main() {
    // W+ = W- = 3: nothing speaks for either side.
    let (d, zeros) = (array![1.0, 2.0, -3.0], Array1::zeros(3));
    println!("wilcoxon: {:?}", wilcoxon(&d.view(), &zeros.view(), "wilcox", true).unwrap());
    for alternative in ["two-sided", "less", "greater"] {
        let r = wilcoxon_signed_rank(&d.view(), &zeros.view(), alternative, true).unwrap();
        println!("wilcoxon_signed_rank, {alternative}: {:?}", r.pvalue);
    }
    // Ten differences, W+ = 45 of 55.
    let (d, zeros) = (array![1.0, 2.0, -3.0, 4.0, 5.0, 6.0, -7.0, 8.0, 9.0, 10.0], Array1::zeros(10));
    for correction in [false, true] {
        let r = wilcoxon_signed_rank(&d.view(), &zeros.view(), "greater", correction).unwrap();
        println!("greater, correction {correction}: {:?}", r.pvalue);
    }
}
```

Output:

```text
wilcoxon: (3.0, 0.7892680261342813)
wilcoxon_signed_rank, two-sided: 0.7892680261342813
wilcoxon_signed_rank, less: 0.39463401306714063
wilcoxon_signed_rank, greater: 0.39463401306714063
greater, correction false: 0.037230915708702746
greater, correction true: 0.03327286067185807
```

## Expected

| Input, with the correction | Crate p | mpmath (true value) | SciPy | Exact distribution |
|---|---|---|---|---|
| 1, 2, -3, two-sided | 0.7892680261342813 | 1 | 1 | 1 |
| 1, 2, -3, less or greater | 0.39463401306714063 | 0.6053659869328594 | 0.6053659869328594 | 0.625 |
| ten differences, W+ = 45, greater | 0.03327286067185807 | 0.04156557135040195 | 0.04156557135040193 | 0.0419921875 |

W+ takes whole values, so P(W+ >= w) is close to the normal tail from w - 1/2, P(W+ <= w) to the one up to w + 1/2. The correction must make p larger; without it the crate gives 0.0372, with
it 0.0333.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). The correction moves W+ by 1/2 against the alternative, and a two-sided p-value above 1, which
means W+ at its centre, is 1. `wilcoxon` and `wilcoxon_signed_rank` share the code. Fixed in full: checked as `scirs2_stats_fix::nonparametric::wilcoxon_signed_rank` and `tests::nonparametric::wilcoxon` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 182 and 76 points pass, worst 2.4e-15.

Off-grid (scratch scan, seed 12905): 600 samples without ties, all alternatives, with and without the correction: the release is wrong at 185 (`wilcoxon_signed_rank`) and 6 (`wilcoxon`), the fix at none (worst 1.4e-15).

## Notes

- Root cause: `src/nonparametric.rs` uses `(w_plus - mean_w - cc) / sd_w` for `less` and `+ cc` for `greater`; the signs belong the other way round. Two-sided, `((w - mean_w).abs() - cc)` turns
  negative at W+ = W- and `z.abs()` makes it 1/2 / sd; `src/tests/nonparametric.rs` does the same with `(w - w_mean + cc)`. SciPy and R leave the correction out
  there.
- Checklist step 2 (part 98): `_mp_wilcoxon` in `reference/rsv_reference/functions.py` (whole-number rank sums, erfc for the normal
  approximation), tested in `reference/tests/test_functions.py` against pair counting (Walsh averages), every sign pattern (exact
  distribution, mean and variance, with ties and zeros), mpmath's normal cdf, SciPy's documented example and a plain double evaluation.
- On `wilcoxon` all 60 one-sided points with the correction fail in `wilcoxon_signed_rank` (list `SIGNED_RANK_CORRECTION`) and the two-sided one with W+ = W- in both functions
  (`WILCOXON_CENTRE`), in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9807, samples of 5 to 100 differences: 1,470 of 1,487 one-sided p-values with the correction are wrong and none is too large; the other 17 are
  so close to 1 that the difference is below 1e-13. All 7 two-sided ones with W+ = W- are below 1. Without the correction, and two-sided off the centre, `wilcoxon_signed_rank` is right to 6e-15, with ties too.
- Gap-map row `scipy.stats.wilcoxon`, where scirs2-stats is another full match.
- Nothing was sent to the crate's authors.
