# 130: scirs2-interpolate Clough-Tocher interpolation loses accuracy far from the origin

- **Crate / version:** scirs2-interpolate 0.6.6 (`triangulation_interp::TriangulationInterpolator`, Clough-Tocher, also through `make_clough_tocher_interpolator`)
- **Severity:** low (inaccuracy: typically 2e-11 of the data's size where the points are 1e6 times as far from 0 as the cloud is wide, 3e-9 at 1e8 times); only absurdly far out does it reach the leading digits (up to 3e-4 at 1e12 times); corrected from medium, as findings 111 and 231 grade such losses
- **Status:** approved (Claude, checklist complete, 2026-12-24); drafted 2026-12-11 (part 63d)
- **Affected inputs:** clouds of points far from the origin compared with their width: from about 1,000 widths on (rarely), at 10,000 most, from 100,000 on nearly all. For example a survey 100 m across in map coordinates (5e5 m) or a day of measurements in seconds since 1970. Clouds near the origin are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::{Array2, arr1};
use scirs2_interpolate::triangulation_interp::{ExteriorHandling, TriangulationInterpolator};

/// Five points moved by (offset, -offset), times `size`; the value at (0.5, 0.375) of the cloud.
fn value(z: [f64; 5], offset: f64, size: f64) -> f64 {
    let cloud = [(0.0, 0.0), (1.0, 0.125), (0.25, 1.0), (1.25, 1.125), (0.625, 0.5)];
    let points = Array2::from_shape_fn((5, 2), |(i, k)| {
        if k == 0 { offset + size * cloud[i].0 } else { size * cloud[i].1 - offset }
    });
    let f = TriangulationInterpolator::clough_tocher_with_options(
        points, arr1(&z), ExteriorHandling::Nan, 1e-14, 100_000).unwrap();
    f.evaluate_point(offset + size * 0.5, size * 0.375 - offset).unwrap()
}

fn main() {
    // The plane 5 + 2 x - 3 y of the cloud, exactly: 4.875 at the point, wherever the cloud is.
    let plane = [5.0, 6.625, 2.5, 4.125, 4.75];
    for (offset, size) in [(0.0, 1.0), (1e4, 1.0), (1e6, 1.0), (1e8, 1.0), (1e10, 1.0 / 64.0)] {
        println!("plane, moved by {offset:e}, size {size}: {:?}", value(plane, offset, size));
    }
    for offset in [0.0, 1e6, 1e8] {
        println!("uneven values, moved by {offset:e}: {:?}", value([0.3, -1.2, 0.8, 2.5, 0.4], offset, 1.0));
    }
}
```

Output:

```text
plane, moved by 0e0, size 1: 4.874999999999999
plane, moved by 1e4, size 1: 4.874999999999699
plane, moved by 1e6, size 1: 4.874999999980748
plane, moved by 1e8, size 1: 4.875000002464223
plane, moved by 1e10, size 0.015625: 4.874979813094184
uneven values, moved by 0e0: 0.22361055165642033
uneven values, moved by 1e6: 0.2236105516668632
uneven values, moved by 1e8: 0.22361055031973537
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `CloughTocher2DInterpolator` |
|---|---|---|---|
| plane, moved by 1e4 | 4.874999999999699 | 4.875 | 4.875000000000001 |
| plane, moved by 1e6 | 4.874999999980748 | 4.875 | 4.875000000000001 |
| plane, moved by 1e8 | 4.875000002464223 | 4.875 | 4.875 |
| plane, 1/64 in size, moved by 1e10 | 4.874979813094184 | 4.875 | 4.875 |
| uneven values, moved by 1e6 | 0.2236105516668632 | 0.22361055165642043557 | 0.22361055165650384 (also wrong, by less) |
| uneven values, moved by 1e8 | 0.22361055031973537 | 0.22361055165642043557 | -0.05915596994175362 (also wrong) |

Every coordinate is exact, so moving the cloud changes nothing: the cloud at 0, where SciPy gives 0.22361055165642035, is the second opinion for the last two rows. A plane is reproduced by any
interpolant of this kind.

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). Inside a triangle all coordinates are taken from its first corner. The differences of the corners are exact or rounded once, while the centroid and the middles of the edges, which the release forms from the coordinates as they are, are rounded to the last digit of numbers that are large compared with the triangle.
All 26 points of `clough_tocher_offset` pass (19 failed), worst error 5.9e-16 ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)). The formulas are those that the crate had, SciPy's element.

Off the grid (scratch scan, not committed; `numpy.random.default_rng(13111 + the sum of the letters' codes of the dataset's name)`, true values by the routes of the datasets, tolerance 1e-13): 120 clouds of 4 to 16 points, up to 1e12 widths from the origin. The release is wrong at 84, the fix at none (worst 1.4e-15).

What changes for users: the last digits of every value (up to 7e-16 of the largest); building the surface takes 5% longer, a point the same 0.28 microseconds. `griddata` with `Cubic` uses it.

## Notes

- Root cause (`src/triangulation_interp/clough_tocher.rs`, `evaluate_in_triangle`): the centroid of the triangle (lines 206 to 209) and the middles of its edges (line 221) are computed from the coordinates as they
  are, so at a distance v from 0 they carry a rounding error of the size of v 2^-53, which is not small next to the triangle. The place of the point in the triangle comes from differences and is right. **Confirmed:** a scratch copy of the
  function, on the crate's own triangles and gradients, gives the crate's values bit for bit at all 1,080 clouds of the scans below; with the coordinates taken from one corner of the triangle it is wrong at none of them (one cloud is refused, see below).
- Checklist step 2 (part 108): `_mp_clough_tocher` in `reference/rsv_reference/functions.py` (Delaunay's triangles decided in exact fractions, the gradients from their linear equations, no iteration), tested in
  `reference/tests/test_functions.py`: no point inside a triangle's circle and no gaps; the gradients minimise the bending energy, integrated edge by edge; the values alone, fitted by a cubic on each third of a triangle, show
  the data, the gradients and continuous first derivatives across every cut and edge; planes and quadratics come back exactly.
- On `clough_tocher_offset` 19 of 26 points fail (`CLOUGH_TOCHER_OFFSET` in `crates/check-scirs2-interpolate/src/expected.rs`), by 1.1e-13 to 2.1e-9 of the scale and by 8.5e-6 at 6e11 widths from 0; the 6 points moved by 100
  and one moved by 1e4 pass. On `clough_tocher`, near 0, none fails for this reason.
- **SciPy** loses fewer digits, but from about 1e6 widths on Qhull often finds triangles that are not Delaunay's, because it squares the coordinates as they are; SciPy's values then differ in the first digit (7 of the 26 points fail). The
  crate moves and scales the points first: its triangles were right at every cloud tried, up to 1e12 widths from 0.
- Off-grid (scratch scans, not committed, rule 6; 60 clouds of 4 to 16 points in a unit square per distance, 3 places each; crate / SciPy wrong): uneven values (`random.Random(10801)`) 0 / 0 at 0 and at 100, 2 / 0 at 1e3, 53 / 21 at 1e4, 57 / 52 at 1e5, 60 / 60 at 1e6,
  59 / 60 at 1e8, 58 / 60 at 1e10; clouds of 100 m at 5e5 28 / 2. Planes (seed 10802) 0 / 0 up to 1e3, 29 / 0 at 1e4, 60 / 0 from 1e5 on, by up to 3.7e-7 at 1e10. Uneven values (seed 10810, 30 clouds each): 30 / 30 at 1e11 (up to 9.3e-6) and at 1e12 (2.7e-4).
- One cloud at 1e5 gave an error instead: "failed to converge". The changes of the last digits stay above the 1e-14 asked for there. With 1e-12 or more it happens only for clouds 10,000 times as wide as high (1 of 150), and with the default 1e-6 never in 900 clouds; it is not counted as a fault.
- **Work-around:** subtract the first point from all points and queries: none of 180 clouds at 1e4, 1e6 and 1e8 is wrong then (worst 2.0e-14). The same helps SciPy (none of the 180 wrong, worst 4.7e-15).
- Gap-map row `scipy.interpolate.CloughTocher2DInterpolator`. Nothing was sent to the crate's authors.
