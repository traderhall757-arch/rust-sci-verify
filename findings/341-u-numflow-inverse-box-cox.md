# 341: u-numflow inverse_box_cox loses up to half of the digits for a small lambda

- **Crate / version:** u-numflow 0.17.0 (`transforms::inverse_box_cox`)
- **Severity:** low (relative errors of about 1e-16 / |lambda|, 1e-8 at lambda = 1e-8; and |lambda| y^2 / 2 below 1e-10, at most 5e-5 for the largest y whose exponential is a double)
- **Status:** approved (Claude, checklist complete, 2027-01-02)
- **Affected inputs:** nonzero |lambda| below about 1e-3. From 1e-10 up the error is that of rounding 1 + lambda y, 1.1e-16, divided by |lambda|: 1e-12 at 1e-4, 1e-8 at 1e-8, 1e-6 just above 1e-10. Below 1e-10 the function returns e^y, whose relative
  error is |lambda| y^2 / 2. lambda = 0 is right, and so are lambda of ordinary size.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add u-numflow@=0.17.0
use u_numflow::transforms::inverse_box_cox;
fn main() {
    for (y, lambda) in [(2.0, 1e-8), (-100.0, 1e-4), (1e-8, 1e-8), (100.0, 1e-12), (100.0, 9.9e-11), (2.0, 0.5)] {
        println!("{y} {lambda:e}: {:?}", inverse_box_cox(&[y], lambda));
    }
}
```

Output:

```text
2 1e-8: Ok([7.389056025405986])
-100 1e-4: Ok([2.2487748498162805e-44])
0.00000001 1e-8: Ok([1.0])
100 1e-12: Ok([2.6881171418161356e43])
100 9.9e-11: Ok([2.6881171418161356e43])
2 5e-1: Ok([4.0])
```

## Expected

The inverse of the Box-Cox transform, (1 + lambda y)^(1 / lambda) = exp(ln(1 + lambda y) / lambda).

| y, lambda | Crate | mpmath (true value) | SciPy `inv_boxcox` |
|---|---|---|---|
| 2, 1e-8 | 7.389056025405986 | 7.3890559511495315 | 7.389055951149532 |
| -100, 1e-4 | 2.2487748498162805e-44 | 2.248774849816482e-44 | 2.248774849816478e-44 |
| 1e-8, 1e-8 | 1 | 1.00000001 | 1.00000001 |
| 100, 1e-12 | 2.6881171418161356e43 | 2.6881171283755497e43 | 2.6881171283755775e43 |
| 100, 9.9e-11 | 2.6881171418161356e43 | 2.6881158111984883e43 | 2.6881158111984556e43 |
| 2, 0.5 | 4 | 4 | 4 |

## Notes

- Root cause: `src/transforms.rs:164-170`. Below 1e-10 the function takes `v.exp()`, as `box_cox` takes the logarithm there (finding 143). Above it takes `(v * lambda + 1.0).powf(1.0 / lambda)`, and the sum has lost the digits of `v * lambda`
  below 1.1e-16, which the power magnifies by 1 / lambda. `ln_1p` keeps them.
- Checklist step 2: `_mp_inv_boxcox` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`. On the dataset `inv_boxcox` the crate fails 118 of 1,261 points: lambda = +-1e-12 (32), +-1e-8 (48) and +-1e-4 (38);
  list `INV_BOXCOX` in `crates/check-u-numflow/src/expected.rs`. Found in part 134, when the fix of 143 was written; the function was in no check before. The same fault as in scirs2-special (finding 157).
- Off-grid (part 134, scratch scan, not committed, rule 6; numpy `default_rng(13404)`, reference mpmath with 60 digits, judged with 1e-13 or 4 times the rounding of the point's own condition number): of 1,924 points with |lambda| below 1e-9 the
  crate fails 774, of 1,050 with |lambda| from 1e-9 to 4 it fails 635, where lambda is below about 1e-3.
- No gap-map score depends on it: the row `scipy.special.inv_boxcox` has xsf for its match, and this function is named as a partial one, because it takes a slice.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the u-numflow patch](../fixes/u-numflow/0001-Fix-skewness-kurtosis-and-the-Box-Cox-transform-for-.patch), held, not submitted (rule 8).
The inverse is `exp(ln_1p(lambda y) / lambda)`, and the exponential alone only below 1e-25, where the next term of the series is lost in rounding for every y. Fixed in full:
checked as `u_numflow_fix::transforms::inverse_box_cox` ([reports/u-numflow-fix-0.1.0.md](../reports/u-numflow-fix-0.1.0.md)), all 1,261 points pass (118 failed), worst 1.0e-14. The scan above: none of the 1,924
points with a small lambda fails, and 5 of the other 1,050, all with 1 + lambda y within rounding of 0, where the product lambda y itself has lost the answer. Speed: 0.92 times the release's.
