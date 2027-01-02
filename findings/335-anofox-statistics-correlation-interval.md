# 335: anofox-statistics pearson and spearman give an interval of no width next to |r| = 1

- **Crate / version:** anofox-statistics 0.10.1 (`correlation::pearson`, `correlation::spearman` with a confidence level)
- **Severity:** low (inaccuracy: the limits are off by at most 1e-8, but the interval has no width)
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** samples with 1 - |r| below 1e-10, but for points exactly on a line, whose interval is one point. For `spearman` that takes more than about 40,000 ranks.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::correlation::pearson;
fn main() {
    let x = [1.0, 2.0, 3.0, 4.0, 5.0];
    for d in [1e-3, 1e-4, 1e-5, 1e-6] {
        let y = [1.0, 2.0, 3.0, 4.0, 5.0 + d];
        let r = pearson(&x, &y, Some(0.95)).unwrap();
        let ci = r.conf_int.unwrap();
        println!("{d:e} off a line: r = {:?}, from {:?} to {:?}", r.estimate, ci.lower, ci.upper);
    }
    let r = std::panic::catch_unwind(|| pearson(&x, &[2.0, 1.0, 4.0, 3.0, 5.0], Some(95.0)));
    println!("at the level 95: panics = {}", r.is_err());
}
```

Output:

```text
1e-3 off a line: r = 0.9999999800079982, from 0.9999996803777647 to 0.9999999987495235
1e-4 off a line: r = 0.9999999998000079, from 0.9999999968026242 to 0.9999999999874907
1e-5 off a line: r = 0.9999999999979998, from 1.0 to 1.0
1e-6 off a line: r = 0.9999999999999798, from 1.0 to 1.0
at the level 95: panics = true
```

## Expected

| Distance from the line | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 1e-4 | 0.9999999968026242, 0.9999999999874907 | 0.9999999968026264, 0.9999999999874908 | 0.999999996802626, 0.9999999999874907 |
| 1e-5 | 1, 1 | 0.9999999999680251, 0.9999999999998749 | 0.9999999999680257, 0.9999999999998749 |
| 1e-6 | 1, 1 | 0.9999999999996803, 0.9999999999999988 | 0.9999999999996805, 0.9999999999999988 |

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. artanh r is arsinh(r / sqrt(1 - r^2)) with 1 - r^2 from the residuals, as in the fix of [finding 088](088-anofox-statistics-correlation-p-value.md). r = 1 and -1 keep an interval of one point, and 3 pairs have the interval from -1 to 1. All points of `pearsonr_ci` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 1.1e-13).

Off the grid: on the scan below the fix is off by at most 2.3e-12, next to a limit of 0, as SciPy is.

## Notes

- Root cause: `src/correlation/pearson.rs` and `spearman.rs` (`fisher_z_confidence_interval`) return r's sign twice where |r| >= 1 - 1e-10. Below that, artanh r from the rounded r loses 2^-53 / (1 - r^2), as the p-value does
  (finding [088](088-anofox-statistics-correlation-p-value.md)). The data give artanh r as arsinh(r / sqrt(1 - r^2)) with 1 - r^2 from the residuals.
- A level that is not one, such as 95 for 95%, panics in statrs's quantile (the last line above), while every other test of the crate returns an error or NaN for it. No answer exists there, so it does not count for the severity. With the fix the
  limits are NaN.
- Checklist step 2: `_mp_pearsonr_ci` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` by the way back (artanh of the limits lies q / sqrt(n - 3) on both sides of artanh r, and the normal
  distribution has the area `level` between -q and q) and by a plain double evaluation.
- On `pearsonr_ci` 17 of 67 points fail, every one with 1 - |r| below 1e-10 and off by more than the tolerance; list `PEARSON_LIMITS` in `crates/check-anofox-statistics/src/expected.rs`. SciPy passes all.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(13244)`, reference the dataset's mpmath route at 50 digits): 1,500 samples of 4 to 40 pairs within 10^U(-9, 1) of a line, five levels: 633 have 1 - |r| below 1e-10 and limits of 1 and 1 or
  -1 and -1; the largest error is 9.3e-9.
- Gap-map row `scipy.stats.pearsonr`. Met while the fix of finding 088 was written (part 132).
- Nothing was sent to the crate's authors.
