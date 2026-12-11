# 096: ndarray-interp CubicSpline not-a-knot is wrong when the last two intervals differ

- **Crate / version:** ndarray-interp 0.6.0 (`interp1d::cubic_spline::CubicSpline`, default boundary condition)
- **Severity:** high (silently wrong: relative errors up to 1.9 on ordinary data)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every not-a-knot spline whose last two intervals have different lengths (x[n-1] - x[n-2] != x[n-2] - x[n-3]); uniform grids, natural, clamped, periodic and mixed first/second-derivative ends are right (worst 4e-16).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add ndarray-interp@=0.6.0 ndarray@0.17
use ndarray::array;
use ndarray_interp::interp1d::cubic_spline::CubicSpline;
use ndarray_interp::interp1d::Interp1DBuilder;

fn main() {
    // default boundary condition is not-a-knot (as in SciPy)
    let x = array![0.0, 1.0, 2.0, 4.0];
    let y = array![0.0, 1.0, 0.0, 1.0];
    let s = Interp1DBuilder::new(y).x(x).strategy(CubicSpline::new()).build().unwrap();
    for q in [0.5, 3.0] {
        println!("s({q}) = {:?}", s.interp_scalar(q).unwrap());
    }
}
```

Output:

```text
s(0.5) = 0.9910714285714286
s(3) = 0.0535714285714286
```

## Expected

| Input (x = [0, 1, 2, 4], y = [0, 1, 0, 1]) | Crate | mpmath (true value) | SciPy `CubicSpline` |
|---|---|---|---|
| s(0.5) | 0.9910714285714286 | 0.890625 (57/64) | 0.890625 |
| s(3) | 0.0535714285714286 | -0.75 | -0.75 |

With four points the not-a-knot spline is the cubic through them, so exact Lagrange
interpolation in rationals gives the true values. Second route: the B-spline interpolant
with knots [x0]*4 + x[2:-2] + [x_{n-1}]*4 solved in mpmath at 50 digits agrees with the
second-derivative system to 1e-35 on all scan cases (same doubles at 100 digits).

## Notes

- Root cause: `src/interp1d/strategies/cubic_spline.rs:635` sets `a_mid[len - 1] = dx_1`
  (the last interval). SciPy's not-a-knot row (`scipy/interpolate/_cubic.py`,
  `A[1, -1] = dx[-2]`) uses the second-to-last interval, `dx_2` in the crate. The
  right-hand side (lines 637-645) and the left end (line 600) are right: left not-a-knot with
  a right natural end matches SciPy to 3.3e-16, left natural with right not-a-knot is 0.65 off.
- Off-grid (scratch scan, numpy `default_rng(12345)`): 200 cases, n uniform in 4..30, x
  sorted U(0, 10) with ends 0 and 10, y ~ N(0, 1), 10 queries each, every 10th case a
  uniform grid. 174 of the 180 non-uniform cases have normwise error above 1e-6 (median
  6.2e-2, max 1.89, min 8.6e-9 where the last two intervals are nearly equal); the 20 uniform
  controls are at most 5.5e-16.
- The crate offers no derivative method, so only values were checked.
- Gap-map row `scipy.interpolate.CubicSpline` (wrong).
