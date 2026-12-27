# 304: scirs2-stats partial correlation depends on the size and the position of the control

- **Crate / version:** scirs2-stats 0.6.6 (`partial_corr`, `partial_corrr`; without default features)
- **Severity:** high (silently wrong: r = 0.808 where it is 0.799 for a control around 1e8 with a spread of 3; no correct digit from about 1e9); medium for small controls (an error)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** controls far from 0 compared with their spread: the relative error of r is about 1e-16 (|mean| / spread)^2, 1e-12 at 1e4 times, 1e-4 at 1e6
  times, everything from 1e8 times, or the error "Coefficient matrix is singular". Controls with a sum of squares below 2.2e-16 (values below about 1e-8): that error, always.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{array, Array2};
use scirs2_stats::partial_corrr;
fn main() {
    let x = array![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
    let y = array![2.0, 1.0, 4.0, 3.0, 7.0, 5.0, 8.0, 6.0];
    let z: Array2<f64> = array![[3.0], [1.0], [4.0], [1.0], [5.0], [9.0], [2.0], [6.0]];
    for (scale, loc) in [(1.0, 0.0), (1.0, 2e3), (1.0, 1e6), (1.0, 1e8), (1e-9, 0.0)] {
        let r = partial_corrr(&x, &y, &(&z * scale + loc), "two-sided");
        println!("z times {scale:e} plus {loc:e}: {r:?}");
    }
}
```

Output:

```text
z times 1e0 plus 0e0: Ok((0.7992605228609738, 0.03102127051858079))
z times 1e0 plus 2e3: Ok((0.799260522860969, 0.031021270518582583))
z times 1e0 plus 1e6: Ok((0.7992605228599788, 0.03102127051894743))
z times 1e0 plus 1e8: Ok((0.8082505483879854, 0.02780699836996674))
z times 1e-9 plus 0e0: Err(InvalidArgument("Coefficient matrix is singular and cannot be solved. Try regularization or check for linear dependencies."))
```

## Expected

A constant is removed together with the control, so neither its size nor its distance from 0 matters: r and p are the same in all five cases.

| Control | Crate r, p | mpmath (true values) | NumPy's least squares, then the t-test |
|---|---|---|---|
| z | 0.7992605228609738, 0.03102127051858079 | 0.799260522860974, 0.03102127051858072 | 0.799260522860974, 0.031021270518580692 |
| z + 1e6 | 0.7992605228599788, 0.03102127051894743 | the same | 0.7992605228642892, 0.03102127051735909 |
| z + 1e8 | 0.8082505483879854, 0.02780699836996674 | the same | 0.8333333260119049, 0.01986805362270582 (wrong too) |
| z times 1e-9 | an error | the same | 0.799260522860974, 0.031021270518580692 |

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). The controls are centred, scaled and made orthogonal one after the other, and the projections of x and y on them
removed twice. Fixed in full: checked as `scirs2_stats_fix::correlation::partial_corrr` and `partial_corr` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 150 points of
`partial_corr` pass (111 failed, 39 of them here, the others by findings 171 and 174), worst 4.2e-14 (tolerance 2e-12).

Off-grid (scratch scan, seed 12904): 600 samples of n = 4 to 40 per kind. Control of size 10^U(-149, 149): the release gives the error for 300. 10^U(0, 12) added to the control: the median error of r is
1.6e-4 for 1e6 to 1e8 and 40% above, with 57 errors. The fix is right at all 2,400 samples, ordinary ones and other sizes of x and y included (worst 6.6e-13, the p-value of a sample next to a line).

## Notes

- Root cause: `compute_residuals` in `src/correlation.rs` solves the normal equations of the control and a constant, whose condition number is the square of the design's, and
  `simple_linear_solve` takes a pivot below 2.2e-16 as 0, whatever the size of the data.
- Checklist step 2: dataset `partial_corr` (part 129), `_mp_partial_corr` in `reference/rsv_reference/functions.py` from exact rational sums. `reference/tests/test_functions.py` compares r with Yule's recursion
  from the three correlations and the p-value with the null density of r, and shows that a plain double evaluation meets the tolerance.
- SciPy has no partial correlation, so there is no gap-map row. List `PARTIAL_CONTROL` in `crates/check-scirs2-stats/src/expected.rs`.
- Nothing was sent to the crate's authors.
