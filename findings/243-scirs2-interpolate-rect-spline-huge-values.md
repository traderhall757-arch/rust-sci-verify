# 243: scirs2-interpolate RectBivariateSpline refuses values above about 1e168

- **Crate / version:** scirs2-interpolate 0.6.6 (`bivariate::RectBivariateSpline`)
- **Severity:** medium (an error, and only for values beyond 1e150; see question 10 in `docs/status.md`)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** interpolation (s = 0) of values z above about 1e168 to 1e171, depending on the data. Smaller values, down to 1e-300, are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::{Array2, array};
use scirs2_interpolate::bivariate::RectBivariateSpline;

fn main() {
    let x = array![0.0, 0.5, 1.25, 2.0, 2.5, 3.25, 4.0, 4.5];
    let y = array![-1.0, -0.25, 0.5, 1.0, 2.0, 2.5, 3.5];
    let z = Array2::from_shape_fn((8, 7), |(i, j)| ((6101 * (7 * i + j) + 217) % 1000) as f64 / 500.0 - 1.0);
    for size in [1.0, 1e150, 1e165, 1e170, 1e175, 1e300] {
        let s = RectBivariateSpline::new(&x.view(), &y.view(), &(&z * size).view(), None, 3, 3, None);
        match s.and_then(|s| s.ev(&array![1.0].view(), &array![0.75].view(), 0, 0)) {
            Ok(v) => println!("z x {size:e}: {:?}", v[0]),
            Err(e) => println!("z x {size:e}: {e}"),
        }
    }
}
```

Output:

```text
z x 1e0: 0.4347340203790681
z x 1e150: 4.3473402037906865e149
z x 1e165: 4.3473402037906834e164
z x 1e170: Computation error: RectBivariateSpline: the knot placement broke down (non-finite residual) after all x-knots were placed (SciPy's fpregr defect for odd kx; SciPy returns an invalid spline here); use another s or an even kx
z x 1e175: Computation error: RectBivariateSpline: the knot placement broke down (non-finite residual) after all x-knots were placed (SciPy's fpregr defect for odd kx; SciPy returns an invalid spline here); use another s or an even kx
z x 1e300: Computation error: RectBivariateSpline: the knot placement broke down (non-finite residual) after all x-knots were placed (SciPy's fpregr defect for odd kx; SciPy returns an invalid spline here); use another s or an even kx
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `RectBivariateSpline` |
|---|---|---|---|
| z as given | 0.4347340203790681 | 0.43473402037906849 | 0.43473402 (right) |
| z times 1e165 | 4.3473402037906834e164 | 4.3473402037906843e164 | right |
| z times 1e170 | an error | 4.3473402037906844e169 | right |
| z times 1e300 | an error | 4.3473402037906849e299 | right |

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). Above 1e150 the values are fitted in units of their size, a power of two, and the smoothing factor with them. If a coefficient itself is not representable (values at the very end of the range) that is an `Overflow` error. All 64 points of `rect_bivariate_spline` pass (5 failed for this reason), worst error 3.1e-16 ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; `numpy.random.default_rng(13111 + the sum of the letters' codes of the dataset's name)`, true values by the routes of the datasets, tolerance 1e-13): 190 grids of 6 to 8 points an axis, of sizes up to 1e307. The release is wrong or refuses at 72, for this reason or that of finding [244](244-scirs2-interpolate-rect-spline-derivatives.md), the fix at none (worst 4.8e-16).

What changes for users: an answer instead of an error.

## Notes

- Root cause: after the fit the sum of the squared differences between data and spline is formed. For an interpolating spline they are rounding errors of about 1e-16 z; their squares overflow from z of about 1e169 on. `src/bivariate/regrid.rs`, line 281,
  then reports that the knot placement broke down, although for s = 0 the sum decides nothing. SciPy's Fortran goes on and returns the right spline. The message blames a fault of SciPy's that these data do not meet. **Confirmed** by the threshold and by dividing z by its size.
- Checklist step 2 (part 110): `_mp_rect_bivariate_spline` in `reference/rsv_reference/functions.py` (exact fractions), tested in `reference/tests/test_functions.py` against splines written as sums of truncated powers.
- On `rect_bivariate_spline` 5 of 64 points fail, all with z times 1e300 (`RECT_BIVARIATE_SPLINE_HUGE` in `crates/check-scirs2-interpolate/src/expected.rs`). SciPy passes them.
- Off-grid (scratch scan, not committed, rule 6; Rust `StdRng`, seed 11014, 200 random grids per size): none refused up to 9.2e164, 2 at 9.4e167, 103 at 7.5e168, 169 from 9.7e170 to 1.3e300. No result that is given is wrong.
- **Work-around:** divide z by its largest value and multiply the result by it.
- Gap-map row `scipy.interpolate.RectBivariateSpline`. Nothing was sent to the crate's authors.
