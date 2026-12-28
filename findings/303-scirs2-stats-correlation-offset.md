# 303: scirs2-stats Pearson correlation and regression p-values lose digits for data far from 0

- **Crate / version:** scirs2-stats 0.6.6 (`pearson_r`, `pearsonr`, `linregress`; without default features)
- **Severity:** high (silent: a relative error in p of up to 1e-6 where the values are 1e11 times their spread, and of 33% at 1e14 times), the grading of findings 180 and 185
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** x and y both far from 0 compared with their spread: the relative error of r is about (1e-16 |mean| / spread)^2 times a factor of up to 1,000,
  above 1e-12 from about 1e9 times the spread. Time stamps in microseconds (1.8e15) of events some milliseconds apart are such data. If only one of the two is far from 0, nothing is lost.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::{linregress, pearson_r, pearsonr};
fn main() {
    let (x, y) = (array![1.0, 2.0, 3.0, 4.0, 5.0], array![2.0, 1.0, 4.0, 3.0, 7.0]);
    for loc in [0.0, 1e12, 1e14, 1e15] {
        let (x, y) = (&x + loc, &y + loc);
        let (_, _, r, p, _) = linregress(&x.view(), &y.view()).unwrap();
        println!("{loc:e}: pearson_r {:?}, pearsonr {:?}, linregress r {r:?}, p {p:?}",
            pearson_r(&x.view(), &y.view()).unwrap(),
            pearsonr(&x.view(), &y.view(), "two-sided").unwrap());
    }
}
```

Output:

```text
0e0: pearson_r 0.824163383692134, pearsonr (0.824163383692134, 0.08613863131395931), linregress r 0.824163383692134, p 0.08613863131395931
1e12: pearson_r 0.8241633836342049, pearsonr (0.8241633836342049, 0.08613863135573209), linregress r 0.8241633836342049, p 0.08613863135573209
1e14: pearson_r 0.8241595872699963, pearsonr (0.8241595872699963, 0.08614136893455775), linregress r 0.8241595872699963, p 0.08614136893455775
1e15: pearson_r 0.8241026472328091, pearsonr (0.8241026472328091, 0.08618243190786473), linregress r 0.8241026472328091, p 0.08618243190786463
```

## Expected

Adding the same number to every value does not change r or p, and these sums are exact in doubles.

| Added | Crate r, p | mpmath (true values) | SciPy |
|---|---|---|---|
| 0 | 0.824163383692134, 0.08613863131395931 | 0.8241633836921342, 0.08613863131395945 | 0.824163383692134, 0.08613863131395952 |
| 1e12 | 0.8241633836342049, 0.08613863135573209 | the same | 0.8241633836342048, 0.08613863135573238 (wrong too) |
| 1e14 | 0.8241595872699963, 0.08614136893455775 | the same | 0.8241595872699964, 0.08614136893455769 (wrong too) |
| 1e15 | 0.8241026472328091, 0.08618243190786473 | the same | 0.824102647232809, 0.08618243190786497 (wrong too) |

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). `pearsonr` and `linregress` take every value relative to the first one, without rounding, and
form the sums about the means with compensated summation. `pearson_r` keeps its plain sums, corrects them for the rounding of the means, and
changes to the exact way where that correction is not small. Fixed in full: checked as `scirs2_stats_fix::correlation::pearsonr`, `pearson_r` and
`regression::linear::linregress` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 36 points of `pearsonr_offset` pass (24 failed), worst 3.4e-15.

Off-grid (scratch scan, seed 12902): 600 samples of n = 3 to 40 with 10^U(0, 15) added to x and to y: the release is wrong at 401 for `pearsonr` (the p = 1 of finding 171 among them),
283 for `pearson_r` and 317 for `linregress`, the fix at none (worst 8.7e-15).

## Notes

- Root cause: the means are rounded, by up to 2^-53 |mean| each and a multiple of that for the sum, and the deviations from them no longer add up to 0. Their
  products are too large by n times the product of the two errors (`src/correlation.rs` and `src/regression/linear.rs`).
- Checklist step 2: dataset `pearsonr_offset` (part 129), `_mp_pearsonr` in `reference/rsv_reference/functions.py` with exact rational sums. `reference/tests/test_functions.py` tests its bounds and that a plain
  double evaluation, with a second pass for the mean, meets the tolerance. SciPy fails the same 24 points, so this is judged by mpmath alone (question 7 in `docs/status.md`).
- List `PEARSON_OFFSET` in `crates/check-scirs2-stats/src/expected.rs`.
- Nothing was sent to the crate's authors.
