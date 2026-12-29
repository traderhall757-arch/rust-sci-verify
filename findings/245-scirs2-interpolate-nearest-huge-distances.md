# 245: scirs2-interpolate nearest-point interpolation returns the first point for distances beyond about 1e154 or below 1e-162

- **Crate / version:** scirs2-interpolate 0.6.6 (`scattered_nd::make_nearest_neighbor_interpolator`, `griddata::griddata` with `GriddataMethod::Nearest`)
- **Severity:** medium (silently wrong, but only for distances beyond 1e150 or below 1e-150; see question 10 in `docs/status.md`)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** points and queries whose distances are above about 1.3e154 or below about 1e-160.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::array;
use scirs2_interpolate::griddata::{GriddataMethod, griddata};
use scirs2_interpolate::scattered_nd::make_nearest_neighbor_interpolator;

fn main() {
    let points = array![[0.0, 0.25], [1.5, 0.0], [3.25, 0.5], [0.75, 1.625], [2.125, 1.875]];
    let z = array![1.0, 2.0, 3.0, 4.0, 5.0];
    let query = array![[3.0, 0.75], [2.0, 2.0], [1.0, 1.5]]; // nearest: points 3, 5 and 4
    for size in [1.0, 1e150, 1e155, 1e160, 1e-155, 1e-163] {
        let (p, q) = (&points * size, &query * size);
        let f = make_nearest_neighbor_interpolator(p.clone(), z.clone()).unwrap();
        let g = griddata(&p.view(), &z.view(), &q.view(), GriddataMethod::Nearest, None, None).unwrap();
        println!("x {size:e}: {:?}, griddata {:?}", f.evaluate(&q.view()).unwrap().to_vec(), g.to_vec());
    }
}
```

Output:

```text
x 1e0: [3.0, 5.0, 4.0], griddata [3.0, 5.0, 4.0]
x 1e150: [3.0, 5.0, 4.0], griddata [3.0, 5.0, 4.0]
x 1e155: [1.0, 1.0, 1.0], griddata [1.0, 1.0, 1.0]
x 1e160: [1.0, 1.0, 1.0], griddata [1.0, 1.0, 1.0]
x 1e-155: [3.0, 5.0, 4.0], griddata [3.0, 5.0, 4.0]
x 1e-163: [1.0, 1.0, 1.0], griddata [1.0, 1.0, 1.0]
```

## Expected

| Points and queries times | Crate | True (exact fractions) | SciPy `NearestNDInterpolator` |
|---|---|---|---|
| 1, 1e150, 1e-155 | 3, 5, 4 | 3, 5, 4 | 3, 5, 4 |
| 1e155, 1e160 | 1, 1, 1 | 3, 5, 4 | NaN (also wrong) |
| 1e-163 | 1, 1, 1 | 3, 5, 4 | 1, 1, 1 (also wrong) |

A factor on all coordinates does not change which point is nearest, so the first row, where SciPy agrees, is the second opinion for the others.

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). When the sum of the squares is not a normal number (distances above 1e154 or below 1e-154) the distance is formed in units of the largest difference. Where a coordinate is above 2^1000 all are taken 2^-20 times, because the distance itself may not be representable. Ordinary distances keep their bits. All 38 points of `nearest_nd` pass for both functions (4 failed for each) ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; `numpy.random.default_rng(13111 + the sum of the letters' codes of the dataset's name)`, true values by the routes of the datasets, tolerance 1e-13): 240 clouds in 2 to 4 dimensions, of sizes from 2^-1022 to 2^1022. The release is wrong at 146, the fix at none, for both functions.

What changes for users: the right point at every size; 121 instead of 113 nanoseconds for one of 200 points. Shepard's method and the average of the k nearest points measure distances with the same function: at sizes of 1e-160 and 1e160, where the release is wrong or gives an error, both agree now with the same points at size 1.

## Notes

- Root cause: the search compares squares of distances, which are infinite above 2^512 = 1.3e154 and 0 (or a few digits) below about 1e-162. All points are then equally far and the first one is kept. Lead, from
  `nearest_neighbor_interpolate` (`src/scattered_nd.rs`, line 522) and its k-d tree; the threshold found by the scan is that of the squares.
- Checklist step 2 (part 110): `_mp_nearest_nd` in `reference/rsv_reference/functions.py` compares exact squares of distances; the test in `reference/tests/test_functions.py` orders the points by |p|^2 - 2 p q instead and shows that the two nearest differ by more than 0.8%.
- On `nearest_nd` 4 of 38 points fail for each of the two functions, coordinates times 2^-532 and 2^532 (`NEAREST_ND` in `crates/check-scirs2-interpolate/src/expected.rs`). SciPy fails the same 4.
- Off-grid (scratch scan, not committed, rule 6; Rust `StdRng`, seed 11015, 200 random clouds per size): 46 of 200 wrong at 1.3e154, all from 1e155 on; all wrong at 2.8e-163, none at 2.8e-160, nor at any size scanned between these limits.
- **Work-around:** divide all coordinates by the width of the cloud.
- Gap-map rows `scipy.interpolate.NearestNDInterpolator` and `scipy.interpolate.griddata`. Nothing was sent to the crate's authors.
