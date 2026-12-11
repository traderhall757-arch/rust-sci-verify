# 130: scirs2-interpolate Clough-Tocher interpolation loses accuracy far from the origin

- **Crate / version:** scirs2-interpolate 0.6.6 (`triangulation_interp`, Clough-Tocher evaluation)
- **Severity:** medium (relative error about 2e-17 times offset / cloud size: 4e-12 at offset 1e6, above 1e-6 at a ratio of about 6e10)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** point clouds whose distance from the origin is large compared with their size, for example projected map coordinates in metres (offset 1e6, error 1e-11 to 1e-9). Data near the origin are within 6e-16.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::Array2;
use scirs2_interpolate::triangulation_interp::{ExteriorHandling, TriangulationInterpolator};

fn main() {
    // f(x, y) = 5 + 2 (x - 1e6) - 3 (y + 1e6), sampled exactly at points near (1e6, -1e6)
    let (ox, oy): (f64, f64) = (1e6, -1e6);
    let local: [(f64, f64); 5] = [(0.0, 0.0), (1.0, 0.125), (0.25, 1.0), (1.25, 1.125), (0.625, 0.5)];
    let mut pts = Vec::new();
    let mut f = Vec::new();
    let mut g = Vec::new();
    for &(a, b) in &local {
        pts.extend([ox + a, oy + b]);
        f.push(5.0 + 2.0 * a - 3.0 * b);
        g.extend([2.0, -3.0]); // exact gradients
    }
    let p = Array2::from_shape_vec((5, 2), pts).unwrap();
    let ct = TriangulationInterpolator::with_gradients(
        p.clone(), f.clone().into(), Array2::from_shape_vec((5, 2), g).unwrap(), ExteriorHandling::Nan).unwrap();
    let est = TriangulationInterpolator::clough_tocher_with_options(
        p, f.into(), ExteriorHandling::Nan, 1e-14, 100000).unwrap();
    let (qa, qb): (f64, f64) = (0.5, 0.375);
    let exact = 5.0 + 2.0 * qa - 3.0 * qb; // 4.875, exactly representable
    for (name, ip) in [("given exact gradients", &ct), ("estimated, tol=1e-14", &est)] {
        let v = ip.evaluate_point(ox + qa, oy + qb).unwrap();
        println!("{name}: {v:?}  exact {exact:?}  rel err {:.3e}", (v - exact).abs() / exact);
    }
    println!("estimated gradients: {:?}", est.gradients().unwrap());
}
```

Output:

```text
given exact gradients: 4.874999999980748  exact 4.875  rel err 3.949e-12
estimated, tol=1e-14: 4.874999999980748  exact 4.875  rel err 3.949e-12
estimated gradients: [[1.999999999999998, -3.000000000000002], [2.0000000000000018, -2.9999999999999982], [2.000000000000003, -2.9999999999999987], [1.9999999999999982, -3.000000000000001], [2.000000000000001, -2.9999999999999996]]

The same program with offset (1e10, -1e10), points scaled by 1/64 and gradients (128, -192):
given exact gradients: 4.874979813094184  exact 4.875  rel err 4.141e-6
```

## Expected

The data are linear and every input is exactly representable, so any C1 Clough-Tocher
interpolant reproduces f exactly: 4.875. SciPy 1.18.1 `CloughTocher2DInterpolator(P, F,
tol=1e-14, maxiter=100000)` gives 4.875000000000001 at offset 1e6 (same triangles as the crate)
and 4.875 at offset 1e10. For general data, an mpmath reference (the exact fixed point of
SciPy's gradient iteration and SciPy's element, at 50 and 100 digits) gives crate errors of
6.0e-11 at offset 1e6 where SciPy has 2.4e-12.

## Notes

- Root cause (`src/triangulation_interp/clough_tocher.rs`, `evaluate_in_triangle` at line 195):
  the sub-triangle centroid (lines 206-209) and the edge midpoints (lines 221-222) are computed
  in absolute coordinates, so at offset o they carry rounding of about ulp(o), which is not small
  next to the triangle; the Bezier ordinates are then built for a centroid that does not match
  the barycentric coordinates (which are computed from differences, as in SciPy). A float64
  emulation reproduces the crate's 4.874999999980748 bit for bit, and with coordinates relative
  to one vertex gives exactly 4.875.
- Off-grid (part 63d scratch scans): numpy `default_rng(6305)`, linear data on 30 dyadic points
  in a box of side s offset by (o, -o): s = 1 gives 2.0e-11 at o = 1e6, 1.8e-9 at 1e8, 2.8e-7 at
  1e10; s = 1/64 gives 9.7e-10 at 1e6, 1.21e-6 at 1e9, 2.1e-5 at 1e10. SciPy stays at or below
  9e-16 throughout. `default_rng(6302)`, general data: 5.1e-11 at offset 1e6 against SciPy's
  8.6e-13.
- Gap-map row `scipy.interpolate.CloughTocher2DInterpolator` (`docs/gap-map/spot-checks.csv`).
