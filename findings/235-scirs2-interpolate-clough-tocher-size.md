# 235: scirs2-interpolate Clough-Tocher interpolation is wrong or refuses when distances are below about 1e-103 or above 1e102

- **Crate / version:** scirs2-interpolate 0.6.6 (`triangulation_interp::TriangulationInterpolator`, Clough-Tocher with estimated gradients, also through `make_clough_tocher_interpolator`)
- **Severity:** high (silently wrong: up to 13% of the data's size), but only where distances between the points are of the size of 1e-107 to 1e-103 or 1e102 to 1e103; medium beyond (an error). SciPy gives the same wrong values and NaN
  **Kept high in part 124** (2026-12-26): distances of 1e-107 to 1e-103 and of 1e102 to 1e103 are ordinary sizes by the rule on extreme numbers ([README.md](README.md), "Severity"), though real data hardly ever have them.
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** points whose distances from their neighbours are below about 1e-103 or above about 2e102, whatever the values are. Real data hardly ever come near.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::Array2;
use scirs2_interpolate::triangulation_interp::{ExteriorHandling, TriangulationInterpolator};

fn main() {
    let cloud = [(0.0, 0.25), (1.5, 0.0), (3.25, 0.5), (0.75, 1.625), (2.125, 1.875), (3.5, 2.25), (1.0, 3.0), (2.75, 3.375)];
    let z = [-0.566, -0.364, -0.162, 0.04, 0.242, 0.444, 0.646, 0.848];
    // The same data, points and values, in another unit (powers of 2, so exactly the same):
    // in that unit the value at the same place is the same.
    for k in [0, -332, -350, -354, -358, -360, 339, 340, 341] {
        let unit = 2f64.powi(k);
        let points = Array2::from_shape_fn((8, 2), |(i, k)| {
            unit * if k == 0 { cloud[i].0 } else { cloud[i].1 }
        });
        let f = TriangulationInterpolator::clough_tocher_with_options(
            points, z.map(|v| unit * v).to_vec().into(), ExteriorHandling::Nan, 1e-14, 100_000);
        match f.and_then(|f| f.evaluate_point(1.5 * unit, 1.0 * unit)) {
            Ok(v) => println!("unit 2^{k} = {unit:.1e}: {:?}", v / unit),
            Err(e) => println!("unit 2^{k} = {unit:.1e}: {e}"),
        }
    }
}
```

Output:

```text
unit 2^0 = 1.0e0: -0.09180146798616548
unit 2^-332 = 1.1e-100: -0.09180146798616548
unit 2^-350 = 4.4e-106: -0.09180146800999436
unit 2^-354 = 2.7e-107: -0.09180165193989584
unit 2^-358 = 1.7e-108: -0.09175346947429447
unit 2^-360 = 4.3e-109: Computation error: Clough-Tocher gradient estimation produced non-finite values (NaN or infinite data values)
unit 2^339 = 1.1e102: -0.09180146798616548
unit 2^340 = 2.2e102: -0.09179220611733385
unit 2^341 = 4.5e102: Computation error: Clough-Tocher gradient estimation produced non-finite values (NaN or infinite data values)
```

## Expected

| Unit | Crate | mpmath (true value) | SciPy `CloughTocher2DInterpolator` |
|---|---|---|---|
| 1 | -0.09180146798616548 | -0.091801467986164741 | -0.09180146798616554 |
| 2^-350 | -0.09180146800999436 | the same | -0.09180146800999438 (also wrong) |
| 2^-358 | -0.09175346947429447 | the same | -0.0917534694742945 (also wrong) |
| 2^-360 | an error | the same | NaN (also wrong) |
| 2^340 | -0.09179220611733385 | the same | NaN (also wrong) |
| 2^341 | an error | the same | NaN (also wrong) |

Another unit does not change the interpolant, so the first row, where SciPy agrees, gives the second opinion for all others.

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). The system for the gradient at a point holds the cubes of the distances to its neighbours. It is formed with the distances in units of their own size now, a power of two, so that ordinary data give the same bits. All 31 points of `clough_tocher` pass (4 failed), worst error 7.4e-16 ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; `numpy.random.default_rng(13111 + the sum of the letters' codes of the dataset's name)`, true values by the routes of the datasets, tolerance 1e-13): 120 clouds of sizes from 2^-505 to 2^505. The release is wrong or refuses at 75, the fix is off at 3, by up to 3.4e-11: small clouds whose values are about 1e-6. The iteration for the gradients stops when they change by less than `tol`, an absolute number, as in SciPy; the 1e-14 asked for is no more than that of them.

What changes for users: right values at every size of the coordinates. Values far from 1 in size still need a `tol` that fits their gradients.

## Notes

- Root cause: `estimate_gradients` (`src/triangulation_interp/clough_tocher.rs`, line 138) divides by the cube of each distance. Below about 1e-103 the cube has lost digits (it is under the smallest normal double, 2.2e-308) and then is 0; above about
  1e102 it is infinite, first for the longest distances only, whose terms then vanish without a word. SciPy's iteration does the same. **Confirmed** by the work-around below, which changes nothing but the unit.
- Checklist step 2 (part 108): `_mp_clough_tocher`, tested as in finding [130](130-scirs2-interpolate-clough-tocher-offset.md).
- On `clough_tocher` 4 of 31 points fail (`CLOUGH_TOCHER` in `crates/check-scirs2-interpolate/src/expected.rs`): 8 points times 2^-366 and 2^366 (errors), 2^-358 (by 7.4e-4 of the scale) and 2^340 (1.8e-3). SciPy fails them too, and 2^332, where Qhull
  refuses; the crate's own triangulation has no such limit.
- Off-grid (scratch scan, not committed, rule 6; `random.Random(10806)`, 24 clouds of 4 to 16 points in a square per size, values scaled alike): 2 wrong at 1.1e-103, 19 at 2.8e-104, all 24 from 7e-105 to 1.1e-106 (up to 1.8e-3 of the scale), 16 wrong (up to 1.5e-2) and 8
  errors at 2.7e-107; 17 wrong (up to 13%) and 6 errors at 9e102, 24 errors at 1.8e103. A scan with seed 10803 found none wrong at 4.5e-103 and at 4.5e102 and only errors from 2^-355 = 1.4e-107 down.
- **Work-around:** divide all coordinates and values by the cloud's width (a power of 2 keeps every digit): of 80 clouds at sizes 2^-380, 2^-352, 2^342 and 2^380 none gives a wrong value then; one is refused because the last digits do not settle to the
  1e-14 asked for (finding 130, notes).
- Gap-map row `scipy.interpolate.CloughTocher2DInterpolator`. Nothing was sent to the crate's authors.
