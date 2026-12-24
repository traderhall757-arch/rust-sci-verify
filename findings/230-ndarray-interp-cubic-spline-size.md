# 230: ndarray-interp CubicSpline fails for very small and very large steps in x

- **Crate / version:** ndarray-interp 0.6.0 (`interp1d::cubic_spline::CubicSpline`)
- **Severity:** high (silently wrong: 68% off with steps of 1e-162), but only for steps in x below about 1e-154; medium above about 1e154 (NaN)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** not-a-knot ends with steps below about 1e-154 (digits lost, 1.2e-5 at 1e-160) or above 1e154 (NaN); natural ends and given second derivatives with steps above 1e154 (NaN). Clamped ends and given first derivatives are right. No size of y matters.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add ndarray-interp@=0.6.0 ndarray@0.17
use ndarray::array;
use ndarray_interp::interp1d::Interp1DBuilder;
use ndarray_interp::interp1d::cubic_spline::{BoundaryCondition, CubicSpline};

fn main() {
    // The same five points with steps of h: s(h / 2) does not depend on h.
    for h in [1.0, 1e-158, 1e-160, 1e-162, 1e154, 1e155] {
        let x = array![0.0, h, 2.0 * h, 3.0 * h, 4.0 * h];
        let y = array![0.3, -1.2, 0.8, 2.5, 0.3];
        let s = |boundary| {
            let spline = CubicSpline::new().boundary(boundary);
            let s = Interp1DBuilder::new(y.clone()).x(x.clone()).strategy(spline).build().unwrap();
            s.interp_scalar(0.5 * h).unwrap()
        };
        println!("{h:e}: {:?} {:?}", s(BoundaryCondition::NotAKnot), s(BoundaryCondition::Natural));
    }
}
```

Output:

```text
1e0: -1.1281249999999998 -0.7834821428571428
1e-158: -1.128125006882158 -0.7834821428571428
1e-160: -1.1281113143159704 -0.7834821428571428
1e-162: -1.8902461719046748 -0.7834821428571428
1e154: NaN -0.7834821428571428
1e155: NaN NaN
```

## Expected

| Step h | Crate, not-a-knot / natural | mpmath (true value) | SciPy `CubicSpline` |
|---|---|---|---|
| 1 | -1.1281249999999998 / -0.7834821428571428 | -1.128125 / -0.78348214285714286 | -1.1281249999999998 / -0.7834821428571428 |
| 1e-160 | -1.1281113143159704 / -0.7834821428571428 | the same | NaN / NaN (also wrong) |
| 1e155 | NaN / NaN | the same | NaN / NaN (also wrong) |

Scaling x does not change an interpolant's values, so h = 1, where SciPy agrees, gives the second opinion for every other h.

## Notes

- Root cause: `src/interp1d/strategies/cubic_spline.rs` forms squares of steps. The not-a-knot rows use `(dx0 + 2 d) dx1` and `dx0^2` (lines
  603-609 and 638-646), which lose digits below the smallest normal double and are infinite above the largest. The rows for a given second derivative use `deriv * dx0^2 / 2`
  (lines 629 and 666), 0 times infinity for a natural end. **Confirmed:** with the products taken in another order (each step
  divided by its neighbour first) in a scratch copy, none of the 300 splines of the scan below is wrong.
- Checklist step 2 (part 106): `_mp_cubic_spline`, tested as in finding [096](096-ndarray-interp-cubic-spline-not-a-knot.md).
- On `cubic_spline` and on `cubic_spline_extrapolate` 5 points each fail for this reason (`SPLINE_SIZE` and `EXTRAPOLATE_SIZE` in
  `crates/check-ndarray-interp/src/expected.rs`): x times 1e160, and even steps times 1e-160 with not-a-knot ends. SciPy fails all of them too. The uneven
  data times 1e-160 also has the fault of 096 and is listed there.
- Off-grid (scratch scan, not committed, rule 6; `numpy.random.default_rng(10602)`, 300 splines of 4 to 11 points with even steps from 1e-170 to 1e170, a third each
  not-a-knot, natural, clamped): 9 of 100 not-a-knot (2 with steps below 1e-163, by up to 8% of the scale; 7 NaN from 2.6e154 on), 9 of 100 natural (NaN from 1.2e155 on), no clamped one.
  SciPy, whose coefficients divide by the square of a step, fails 129 of the 300, from about 1e-105 down and 1e103 up.
- **Work-around:** divide x and the points by the size of a step first. scirs2-interpolate 0.6.6 `CubicSpline` is right at every size.
- Such steps hardly occur in real data; how much they should weigh is question 10 in `docs/status.md`.
- Gap-map row `scipy.interpolate.CubicSpline`. No patch is written here; nothing was sent to the crate's authors.
