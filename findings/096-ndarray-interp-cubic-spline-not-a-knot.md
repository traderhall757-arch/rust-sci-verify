# 096: ndarray-interp CubicSpline not-a-knot is wrong when the last two intervals differ

- **Crate / version:** ndarray-interp 0.6.0 (`interp1d::cubic_spline::CubicSpline`, default boundary condition)
- **Severity:** high (silently wrong on ordinary data: the error is of the size of the data, and grows with the cube of the distance when extrapolating)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every spline with a not-a-knot right end, the default, whose last two intervals have different lengths (x[n-1] - x[n-2] != x[n-2] - x[n-3]), whatever the left end is; the error is largest near the right end and fades away from it. Even steps, a not-a-knot left end with any other right end, natural, clamped, periodic and given first or second derivatives are right.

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
interpolation in rationals gives the true values.

## Notes

- Root cause: `src/interp1d/strategies/cubic_spline.rs:635` sets `a_mid[len - 1] = dx_1`
  (the last interval). SciPy's not-a-knot row (`scipy/interpolate/_cubic.py`,
  `A[1, -1] = dx[-2]`) uses the second-to-last interval, `dx_2` in the crate. The
  right-hand side and the left end are right. **Confirmed** (part 106): with `dx_2` in that line of a
  scratch copy, none of the 400 splines of the scan below is wrong.
- Checklist step 2 (part 106): `_mp_cubic_spline` in `reference/rsv_reference/functions.py`, exact
  fractions from the equations for the slopes, tested in `reference/tests/test_functions.py` against the
  spline as a sum of truncated powers, solved with row exchanges in fractions: no slopes and no pieces, so an
  independent route. Every point of the datasets agrees to 45 digits.
- On `cubic_spline` 22 of the 99 points with three or more data points fail for this reason
  (`SPLINE_KNOT` in `crates/check-ndarray-interp/src/expected.rs`) and on `cubic_spline_extrapolate`
  the same 22 (`EXTRAPOLATE_KNOT`). Finding [230](230-ndarray-interp-cubic-spline-size.md) covers 5 more of each.
- Off-grid (scratch scans, not committed, rule 6; judged by rule C with the dataset's scale and tolerance).
  Part 106, `numpy.random.default_rng(10601)`, 400 splines, n from 4 to 30, x uniform in (0, 10), y normal, 10
  points each, left ends at random: all 180 uneven splines with a not-a-knot right end are wrong, 173 by more than
  1e-6 of the scale; with even steps 0 of 20, with another right end 0 of 200 (worst 7e-16).
  Part 63, `default_rng(12345)`, 200 not-a-knot splines: 174 of the 180 uneven ones have an error above 1e-6 of the
  largest value (median 6.2e-2, largest 1.89), the 20 even ones at most 5.5e-16.
- The crate offers no derivative or integral, so only values are checked.
- **What to use instead:** scirs2-interpolate 0.6.6 `CubicSpline` is right at every point of all four
  spline datasets. With ndarray-interp, a natural or clamped end.
- Gap-map row `scipy.interpolate.CubicSpline`. Nothing was sent to the
  crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the ndarray-interp patch](../fixes/ndarray-interp/0001-Fix-the-not-a-knot-end-and-steps-of-any-size-in-Cubi.patch), held, not submitted (rule 8).
`a_mid[len - 1]` is the second-to-last step, `dx_2`, the mirror image of the entry on the left. Fixed in full: checked as `ndarray_interp_fix::cubic_spline::CubicSpline` ([reports/ndarray-interp-fix-0.1.0.md](../reports/ndarray-interp-fix-0.1.0.md)), every point of both datasets
passes (44 failed through this fault), worst 4.2e-15.

Off-grid (scratch scan, numpy `default_rng(13405)`, reference mpmath with 60 digits solving the spline's equations): 1,500 splines with every kind of end, steps that differ by up to 1e12 times, and steps and values from 1e-150 to 1e150. The release is wrong for nearly every
uneven spline with a not-a-knot end on the right. The patched crate is wrong for 9, all with a not-a-knot end and steps that differ by factors near 1e12, worst 1.6e-8; SciPy is wrong for 8 of the same kind, worst 3.5e-8. **That stays:** the slopes come from a system of equations
that is solved in one pass from left to right, and steps like these make it lose digits. Splines that the release has right, with the ends natural, clamped, periodic or given, are the same to 1e-14, for one and for several columns (`crates/check-ndarray-interp/src/fix.rs`).
Building a spline takes 1.03 times as long, and evaluating it is unchanged.
