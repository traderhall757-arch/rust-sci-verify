# 232: scirs2-interpolate make_lsq_bspline loses digits when a few data points weigh 1000 times more

- **Crate / version:** scirs2-interpolate 0.6.6 (`bspline::make_lsq_bspline` with weights `w`)
- **Severity:** low (inaccuracy: up to 3.2e-13 of the curve's size with weights 1 and 1000, 3.5e-12 with 1 and 10,000 and 2.7e-11 with 1 and a million). SciPy's `LSQUnivariateSpline` loses about the same digits
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** least-squares fits in which some weights are about 1,000 times larger than others or more: 6 of 150 random fits at 1,000, 16 at 10,000, 22 at a million. None of 450 with weights that differ by a factor of 100 or less, and none without weights.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::{Array1, array};
use scirs2_interpolate::bspline::{ExtrapolateMode, make_lsq_bspline};

fn main() {
    // A least-squares spline of degree 5 with the inner knots 1.5 and 4; three points weigh more.
    let x = array![0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.5, 2.25, 3.0, 3.0, 4.0, 4.5, 5.5, 6.0, 6.0];
    let y = array![
        -0.0756, -0.0761, 0.6084, 0.8227, 1.1868, 1.1499, 0.6916, -0.4769, -0.903, -0.927, 0.3107, 0.8719, 0.3335,
        -0.4947, -0.5555
    ];
    let t = array![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.5, 4.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0];
    for heavy in [1.0, 1e3, 1e6] {
        let w: Array1<f64> = (0..15).map(|i| if i % 5 == 2 { heavy } else { 1.0 }).collect();
        let mode = ExtrapolateMode::Extrapolate;
        let s = make_lsq_bspline(&x.view(), &y.view(), &t.view(), 5, Some(&w.view()), mode).unwrap();
        println!("weights 1 and {heavy:e}: {:?}", s.evaluate_array(&array![0.25, 2.7375, 5.515].view()).unwrap().to_vec());
    }
}
```

Output:

```text
weights 1 and 1e0: [0.15283318634544596, -0.8882741686540043, 0.29609535620616906]
weights 1 and 1e3: [0.1746974286121991, -0.8792418934161985, 0.30412793980914193]
weights 1 and 1e6: [0.1746974514038228, -0.8792418810207194, 0.30412794841332796]
```

## Expected

| Weights, q | Crate | mpmath (true value) | SciPy `LSQUnivariateSpline` |
|---|---|---|---|
| 1 and 1, q = 0.25 | 0.15283318634544596 (right) | 0.15283318634544514 | 0.15283318634544463 |
| 1 and 1000, q = 0.25 | 0.1746974286121991 | 0.17469742861222951 | 0.1746974286122186 |
| 1 and 1e6, q = 0.25 | 0.1746974514038228 | 0.17469745140984924 | 0.17469745140761864 (also wrong) |
| 1 and 1e6, q = 2.7375 | -0.8792418810207194 (right) | -0.87924188102069813 | -0.8792418810207167 |

Second opinion for the row where SciPy is wrong too: the same fit as a sum of truncated powers, solved in exact fractions with row exchanges (checklist
step 2 below), gives mpmath's value to 45 digits.

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). The rotations are done with twice the working precision (pairs of numbers, T. J. Dekker, Numer. Math. 18, 1971) when the largest weight is more than ten times the smallest one that is not zero. The loss is a property of rotations of rows of different size, not of the problem (A. J. Cox and N. J. Higham, Stability of Householder QR factorization for weighted least squares problems, 1998).
With weights of one size the fit is the same number as before. All 5 points of this finding pass, on `lsq_spline` (2), `lsq_spline_extrapolate` (1) and `splprep_knots` (2), worst error 9.5e-16 ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; `numpy.random.default_rng(13111 + the sum of the letters' codes of the dataset's name)`, true values by the routes of the datasets, tolerance 1e-13): 210 fits with weights that differ by up to 1e10, evaluated inside the data. The release is wrong at 12, the fix at none (worst 3.3e-15).

What changes for users: a fit with uneven weights takes 6 times as long (100 points, 13 coefficients: 82 instead of 13 microseconds), one with even weights 1.5 times (20), because of finding [231](231-scirs2-interpolate-interp1d-extrapolation.md).

## Notes

- Root cause: `solve_banded_least_squares_givens` (`src/bspline_modules/factory.rs`) turns the rows of the weighted system into a triangle one after the other, in the order of
  the data, without exchanging columns, as FITPACK's `fpcurf` does for SciPy. For rows of very different size that is not enough (A. J. Cox and N. J. Higham, "Stability of
  Householder QR factorization for weighted least squares problems", 1998). Supported: the same rotations written in Python lose the same digits (18 of 150 fits wrong at 1 and
  10,000, worst 3.5e-12), and Householder QR with the rows sorted by size and with column exchanges is right to 1.6e-15 at every point of `lsq_spline` and `lsq_spline_extrapolate`
  (`test_a_plain_double_fit_stays_well_within_the_tolerance`). Not a complete cure: off the grid that method fails too, at 5 of the 150 fits with 1 and 10,000.
- The problem itself is not sensitive: its condition is at most 13.5 on `lsq_spline` (in units of the scale; tested), and below 30 for 143 of the 150 random fits
  at each of 1,000, 10,000 and a million.
- Checklist step 2 (part 107): `_mp_knots_spline` in `reference/rsv_reference/functions.py` (exact fractions: B-splines as polynomials, normal equations), tested in
  `reference/tests/test_functions.py` against truncated powers at every point of the datasets.
- On the grid 5 points fail, all with weights 1 and 1000 (`LSQ_WEIGHTS`, `LSQ_EXTRAPOLATE_WEIGHTS` and `CURVE_WEIGHTS` in
  `crates/check-scirs2-interpolate/src/expected.rs`): 2 of 72 of `lsq_spline` (up to 2.5e-13 of the scale), 1 of 72 of `lsq_spline_extrapolate` (2.7e-13) and 2 of 36 of
  `splprep_knots` (up to 1.5e-13). SciPy fails one of the points in each dataset.
- Off-grid (scratch scan, not committed, rule 6): `numpy.random.default_rng(10701)`, 150 fits per ratio of 12 to 29 points, degree 1 to 5, 1 to 3 inner knots, a quarter of the points heavy.
  Crate / SciPy wrong: 0 / 0 at 1, 10 and 100, 6 / 9 at 1,000, 16 / 13 at 10,000, 22 / 22 at a million.
- rusty-fitpack 0.1.2 `splrep` with given knots, a port of FITPACK, fails where SciPy does (9, 13 and 22 of the same fits).
- Gap-map row `scipy.interpolate.LSQUnivariateSpline`. Nothing was sent to the crate's authors.
