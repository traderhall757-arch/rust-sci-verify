# 195: scirs2-stats wilcoxon_signed_rank treats differences closer than 1e-15 as tied

- **Crate / version:** scirs2-stats 0.6.6 (`wilcoxon_signed_rank`; without default features)
- **Severity:** high (silently wrong: another statistic and p-value for the same ranks)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** samples with |differences| of about 1e-15 and less, or closer than 1e-15 to each other: below about 1e-16 they all count as one tie.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::wilcoxon_signed_rank;
fn main() {
    // Ranks do not change when the differences are multiplied by a constant.
    let (d, zeros) = (array![1.0, 2.0, -3.0, 4.0, 5.0, 6.0, -7.0, 8.0, 9.0, 10.0], Array1::zeros(10));
    for s in [1.0, 1e-14, 1e-15, 1e-16, 1e-20] {
        let r = wilcoxon_signed_rank(&(&d * s).view(), &zeros.view(), "two-sided", false).unwrap();
        println!("times {s:e}: W = {:?}, p = {:?}", r.statistic, r.pvalue);
    }
}
```

Output:

```text
times 1e0: W = 10.0, p = 0.07446183141740549
times 1e-14: W = 10.0, p = 0.07446183141740549
times 1e-15: W = 10.0, p = 0.07427354970552418
times 1e-16: W = 11.0, p = 0.05777957112359726
times 1e-20: W = 11.0, p = 0.05777957112359726
```

## Expected

| Differences times | Crate (min(W+, W-), p) | mpmath (true value) | SciPy |
|---|---|---|---|
| 1e-15 | 10, 0.07427354970552418 | 10, 0.0744618314174055 | 10, 0.07446183141740546 |
| 1e-20 | 11, 0.05777957112359726 | 10, 0.0744618314174055 | 10, 0.07446183141740546 |

Ranks do not change when all differences are multiplied by a constant.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). Only equal values are ties now. Fixed in full: checked as `scirs2_stats_fix::nonparametric::wilcoxon_signed_rank` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)),
every point passes, worst 2.4e-15. The ranking is shared with `mann_whitney_u` ([finding 307](307-scirs2-stats-mann-whitney-u.md)) and `kruskal_wallis_h`, which had the same limit: for 1, 2, 3 against 4, 5, 6 times 1e-17 the latter gave p = 1 and gives 0.0495 now, as for
the values themselves. On 20,000 random ordinary samples `kruskal_wallis_h` gives the same bits as before.

Off-grid (scratch scan, seed 12905): 600 samples of whole numbers times 1e-17 and 600 of any size 10^U(-300, 300): the release is wrong at 593 and 396, the fix at none (worst 1.1e-15).

## Notes

- Root cause: `src/nonparametric.rs`, `(indexed[j + 1].1 - indexed[i].1).abs() < 1e-15`, an absolute limit where equality is meant. The crate's `wilcoxon` compares with `==` and is
  right here.
- Checklist step 2 (part 98): `_mp_wilcoxon` in `reference/rsv_reference/functions.py` (whole-number rank sums, erfc for the normal
  approximation), tested in `reference/tests/test_functions.py` against pair counting (Walsh averages), every sign pattern (exact
  distribution, mean and variance, with ties and zeros), mpmath's normal cdf, SciPy's documented example and a plain double evaluation.
- On `wilcoxon` both samples of tiny values fail (times 1e-20 and 1e-300); list `SIGNED_RANK_SIZE` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9808, 1,000 samples of 5 to 40 differences times 10^U(-300, 300): 462 p-values are off by more than 1e-9, 453 of the 454 below 1e-20 and none above
  1e-12.2; the worst is 48 times the true one.
- Gap-map row `scipy.stats.wilcoxon`, where scirs2-stats is another full match.
- Nothing was sent to the crate's authors.
