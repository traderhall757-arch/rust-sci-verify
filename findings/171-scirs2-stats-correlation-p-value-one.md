# 171: scirs2-stats correlation tests return p = 1 for one-sided tests against the sign and for n = 3

- **Crate / version:** scirs2-stats 0.6.6 (`pearsonr`, `spearmanr`, `kendalltau`, `point_biserialr`, `partial_corrr`; without default features)
- **Severity:** high (silently wrong: 1 where the p-value is 0.5 to 1 in one-sided tests, and 1 instead of 0 for a perfect rank correlation at n = 3)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** (1) `alternative` "less" with a coefficient of 0 or more, and "greater" with one of 0 or
  less, in all three functions: always 1, while the true value lies between 0.5 and 1. (2) every p-value of
  `spearmanr` and `kendalltau` for n <= 3, one- and two-sided: always 1.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::{kendalltau, pearsonr, spearmanr};
fn main() {
    let (x, y) = (array![1.0, 2.0, 3.0, 4.0, 5.0], array![3.0, 1.0, 5.0, 2.0, 4.0]);
    for a in ["less", "greater"] {
        println!("{a}: pearsonr {:?}, spearmanr {:?}, kendalltau {:?}",
            pearsonr(&x.view(), &y.view(), a).unwrap(),
            spearmanr(&x.view(), &y.view(), a).unwrap(),
            kendalltau(&x.view(), &y.view(), "b", a).unwrap());
    }
    let (x, y) = (array![1.0, 2.0, 3.0], array![1.0, 3.0, 2.0]);
    println!("n = 3, two-sided: spearmanr {:?}, kendalltau {:?}",
        spearmanr(&x.view(), &y.view(), "two-sided").unwrap(),
        kendalltau(&x.view(), &y.view(), "b", "two-sided").unwrap());
}
```

Output:

```text
less: pearsonr (0.3, 1.0), spearmanr (0.3, 1.0), kendalltau (0.2, 1.0)
greater: pearsonr (0.3, 0.31191883239053675), spearmanr (0.3, 0.31191883239053675), kendalltau (0.2, 0.31210305738320293)
n = 3, two-sided: spearmanr (0.5, 1.0), kendalltau (0.3333333333333333, 1.0)
```

## Expected

| Input | Crate p | mpmath p (true value) | SciPy p |
|---|---|---|---|
| x = 1..5, y = [3, 1, 5, 2, 4], less: pearsonr and spearmanr (0.3) | 1 | 0.6880811676094636 | 0.6880811676094636, 0.6880811676094635 |
| the same, kendalltau (tau 0.2) | 1 | 0.687896942616797 | 0.687896942616797 |
| x = [1, 2, 3], y = [1, 3, 2], two-sided: spearmanr (0.5) | 1 | 0.6666666666666666 | 0.6666666666666666 |
| the same, kendalltau (tau 1/3) | 1 | 0.6015081344405898 | 0.6015081344405899 |

The two one-sided p-values of a continuous statistic add up to 1: with 0.312 for "greater" the
other is 0.688.

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). The p-value against the sign is one minus the tail of the other
side, and it is computed for every number of pairs above 2 (for `partial_corrr` above 2 plus the number of controls). Fixed in full, in all five functions:
checked as `scirs2_stats_fix::correlation::pearsonr`, `spearmanr`, `kendalltau`, `point_biserialr` and `partial_corrr`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), every point of the datasets `pearsonr` (161), `spearmanr` (153), `kendalltau` (161), `pointbiserialr`
(123) and `partial_corr` (150) passes.

**The same fault in two more functions**, confirmed in part 129: `point_biserialr` (1 against the sign and for n = 3: 48 of 122 defined points) and `partial_corrr` (1 against
the sign and for one or two degrees of freedom, that is n <= 5 with one control: 69 of 150 points).

```rust
use scirs2_core::ndarray::array;
use scirs2_stats::{partial_corrr, point_biserialr};
fn main() {
    let (x, y) = (array![1.0, 2.0, 3.0, 4.0, 5.0], array![3.0, 1.0, 5.0, 2.0, 4.0]);
    let half = array![0.0, 1.0, 1.0, 0.0, 1.0];
    println!("less: point_biserialr {:?}", point_biserialr(&half, &y, "less").unwrap());
    let z = array![[3.0], [1.0], [4.0], [1.0], [5.0]];
    let line = array![1.0, 2.0, 3.0, 4.0, 5.001];
    println!("two-sided: partial_corrr {:?}", partial_corrr(&x, &line, &z, "two-sided").unwrap());
}
```

prints `less: point_biserialr (0.28867513459481287, 1.0)` and `two-sided: partial_corrr (0.9999999871467137, 1.0)`; mpmath gives p = 0.6811909542996991 (SciPy 0.6811909542996989)
and p = 1.2853286334167443e-8.

Off-grid (scratch scans, seeds 12902 and 12904, 600 samples of each kind): for ordinary samples the release is wrong at 199 for `pearsonr`, 245 for
`spearmanr`, 453 for `kendalltau`, 221 for `point_biserialr` and 462 for `partial_corrr` (p = 1 at each of the last two), the fix at none.

## Notes

- Root cause: `src/correlation.rs:1527` and `:1535` (`pearsonr`), `:1638` and `:1646` (`spearmanr`),
  `:1808` and `:1816` (`kendalltau`) return `F::one()` when the coefficient's sign is against the
  alternative, instead of one minus the other tail; `:1610` and `:1717` return 1 for n <= 3 ("p-value
  calculation becomes unreliable", a comment in the code; the documentation does not mention it).
- Checklist step 2 (part 96): `_mp_corr_test` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the centred formula for r, the null density of r
  itself for the p-value (closed forms for n = 3 and 4, quadrature above), and a plain double
  evaluation that stays inside the tolerances.
  For `kendalltau` see finding 100.
- On the datasets 43 of 157 defined points of `pearsonr` fail this way, 56 of 149 of `spearmanr` (19 of them at n = 3) and
  65 of 157 of `kendalltau` (24 at n = 3); lists `PEARSON_SIDE`, `SPEARMAN_SIDE` and
  `KENDALL_SIDE` in `crates/check-scirs2-stats/src/expected.rs`. (Where the true value rounds to 1 the
  crate is right.)
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9607, 1,500 one-sided tests of `pearsonr` and
  `spearmanr` with n = 3 to 40: p = 1 in all 763 against the sign (635 of them beyond the tolerance) and in all 14
  other `spearmanr` tests at n = 3; the 723 remaining ones pass. Seed 9604, `kendalltau` tau-b
  without ties: p = 1 in all 178 one-sided tests against the sign, all 310 others pass.
- Gap-map rows `scipy.stats.pearsonr`, `spearmanr` and `kendalltau`, where scirs2-stats is the
  other full match.
- Nothing was sent to the crate's authors.
