# 244: scirs2-interpolate RectBivariateSpline derivatives lose digits when the values are far from 0

- **Crate / version:** scirs2-interpolate 0.6.6 (`bivariate::RectBivariateSpline::ev` with dx or dy above 0)
- **Severity:** low (inaccuracy: about 1e-11 of the slope with values near 1e4, 1e-7 with values near 1e8). SciPy loses the same digits
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** derivatives of a spline through values z that are far from 0 compared with their changes, from about 1e4 times on. The spline's values themselves are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::{Array2, array};
use scirs2_interpolate::bivariate::RectBivariateSpline;

fn main() {
    let x = array![0.0, 0.5, 1.25, 2.0, 2.5, 3.25, 4.0, 4.5];
    let y = array![-1.0, -0.25, 0.5, 1.0, 2.0, 2.5, 3.5];
    // A plane plus an offset: the slope by x is 2 everywhere.
    let z = Array2::from_shape_fn((8, 7), |(i, j)| 2.0 * x[i] - 3.0 * y[j]);
    for offset in [0.0, 1e4, 1e6, 1e8] {
        let s = RectBivariateSpline::new(&x.view(), &y.view(), &(&z + offset).view(), None, 3, 3, None).unwrap();
        let [value, slope, bend] = [0, 1, 2].map(|dx| s.ev(&array![1.0].view(), &array![0.75].view(), dx, 0).unwrap()[0]);
        println!("+{offset:e}: value {value:?}, slope {slope:?}, second derivative {bend:?}");
    }
}
```

Output:

```text
+0e0: value -0.25000000000000006, slope 1.9999999999999996, second derivative -7.964308225262417e-16
+1e4: value 9999.75, slope 1.9999999999983955, second derivative 5.262189295418552e-12
+1e6: value 999999.7499999999, slope 1.9999999997206515, second derivative 3.3818645229900805e-10
+1e8: value 99999999.75, slope 2.000000011955698, second derivative -5.3363541737282276e-8
```

## Expected

| Input: the plane 2x - 3y plus an offset, slope by x at (1, 0.75) | Crate | mpmath (true value) | SciPy `RectBivariateSpline` |
|---|---|---|---|
| + 0 | 1.9999999999999996 | 2 | 2.0 |
| + 1e4 | 1.9999999999983955 | 2 | 1.9999999999983955 (also wrong) |
| + 1e8 | 2.000000011955698 | 2 | 2.000000011955698 (also wrong) |

Second opinion where SciPy is wrong too: the slope of a plane is known, and the first row.

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). The fit is linear in z and reproduces constants. When all values are between half and twice the first one, the spline is fitted to the differences from it, which are exact, and the derivatives come from those coefficients; the constant is added to the coefficients that the spline shows. All 64 points of `rect_bivariate_spline` pass (4 failed for this reason) ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)).

Off the grid: with the scan of finding [243](243-scirs2-interpolate-rect-spline-huge-values.md), a third of whose grids had values up to 1e12 from zero.

What changes for users: with values far from zero the derivatives get their digits and the values change in the last one (up to 5.6e-15 with smoothing or without, against the release's); otherwise every number is the same. A grid of 30 by 30 takes 47 instead of 41 microseconds, a derivative at one point 3.0 instead of 1.5, because the coefficients are copied. `SmoothBivariateSpline` and `LSQBivariateSpline` are not changed.

## Notes

- Root cause: the coefficients of the spline are of the size of z, each with a rounding error of about 1e-16 z from solving the equations. A derivative is made of differences of neighbouring coefficients, in which the offset cancels and the
  errors stay. SciPy does the same. **Confirmed** by the work-around below. Data far from 0 are judged strictly (owner, 2026-12-24, question 7).
- Checklist step 2: as finding [243](243-scirs2-interpolate-rect-spline-huge-values.md).
- On `rect_bivariate_spline` 4 of 64 points fail: all derivatives with z + 1e8 (`RECT_BIVARIATE_SPLINE_OFFSET` in `crates/check-scirs2-interpolate/src/expected.rs`). SciPy fails the same 4.
- Off-grid (scratch scans, not committed, rule 6; Rust `StdRng`, seeds 11010 to 11013, 200 random grids for each offset): the value is never wrong; first and second derivatives are wrong for 0 to 2 grids at + 1e2 and for all 200 from + 1e4 on, by up to 1.2e-11 of the
  scale there and 1.7e-7 at + 1e8.
- **Work-around:** subtract one of the values, such as z[(0, 0)], from all z first. Derivatives need no correction afterwards.
- Gap-map row `scipy.interpolate.RectBivariateSpline`. Nothing was sent to the crate's authors.
