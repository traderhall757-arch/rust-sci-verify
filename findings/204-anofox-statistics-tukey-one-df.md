# 204: anofox-statistics gives no Tukey p-value or critical value for one degree of freedom

- **Crate / version:** anofox-statistics 0.10.1 (`ptukey`, `qtukey`, and `tukey_hsd`, which calls them)
- **Severity:** medium (NaN instead of an ordinary number, and `tukey_hsd` returns it inside an `Ok` result)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every q > 0 and every p when df < 2; for whole numbers that is df = 1, one observation more than there are groups. Documented for `ptukey` ("Returns NaN for ... df < 2"), as in R.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{ptukey, qtukey, tukey_hsd};
fn main() {
    println!("ptukey(3.5, 2, 1, upper)  = {:?}", ptukey(3.5, 2.0, 1.0, 1.0, false));
    println!("qtukey(0.95, 2, 1, lower) = {:?}", qtukey(0.95, 2.0, 1.0, 1.0, true));
    let r = tukey_hsd(&[1.0, 2.0, 9.0], &[0, 0, 1], 0.95).unwrap();
    println!("tukey_hsd: p = {:?}, limits {:?} {:?}", r.comparisons[0].p_value, r.comparisons[0].conf_low, r.comparisons[0].conf_high);
}
```

Output:

```text
ptukey(3.5, 2, 1, upper)  = NaN
qtukey(0.95, 2, 1, lower) = NaN
tukey_hsd: p = NaN, limits Some(NaN) Some(NaN)
```

## Expected

| Call | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| ptukey(3.5, 2, 1, upper) | NaN | 0.24446348527166453 | 0.2444634852716644 |
| qtukey(0.95, 2, 1, lower) | NaN | 17.969287064187505 | 17.969287064187434 |

For k = 2 and df = 1 the first is 2 P(T_1 > 3.5 / sqrt 2) = 1 - (2 / pi) atan(3.5 / sqrt 2), and the second sqrt(2) tan(0.95 pi / 2).

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The new integrals of [finding 122](122-anofox-statistics-tukey-distribution.md) take every number of degrees of freedom above 0, and below 1 they sum the long tail of ln s as the geometric series that it is. All points with one degree of freedom pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md)).

What changes for users: a number where R gives NaN. `tukey_hsd` with one residual degree of freedom has p-values and limits now.

## Notes

- Root cause: `src/posthoc/tukey_dist.rs`, `ptukey` and `qtukey`: `if df < 2.0 || ... { return f64::NAN; }`, taken over from R's `ptukey.c`. The distribution is defined for every df > 0;
  the limit belongs to the quadrature that follows (finding 122), whose fixed panels cannot follow the density of the mean square near 0 when df is small.
- It is documented, but documented limits count here (owner, 2026-12-12, on `boxcox`), and SciPy and the dataset's route have no such limit.
- Checklist step 2 (part 100): the routes `_mp_studentized_range_sf` and `_mp_studentized_range_ppf` of finding 122, tested for df = 1 against Student's t for k = 2 and a single integral for k = 3.
- On `studentized_range_sf` all 70 points with df = 1 and q > 0 fail (`PTUKEY_ONE_DF` in `crates/check-anofox-statistics/src/expected.rs`), and on `studentized_range_ppf` 65 (`QTUKEY_ONE_DF`: every p below 1, also p = 0, where the quantile is 0; at the pole p = 1 NaN is accepted).
- Off-grid: the check comes before any arithmetic, so it holds for every such input; a scan of 40 random points (seed 10005, df uniform in (0, 2), q = 10^U(-1, 2), p uniform) gave NaN at all 40.
- Gap-map rows `scipy.stats.studentized_range.sf` and `scipy.stats.studentized_range.ppf`.
- Nothing was sent to the crate's authors.
