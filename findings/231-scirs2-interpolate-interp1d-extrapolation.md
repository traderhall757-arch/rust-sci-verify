# 231: scirs2-interpolate interp1d (cubic, quadratic) loses digits when extrapolating data far from 0

- **Crate / version:** scirs2-interpolate 0.6.6 (`spline::interp1d_scipy_with`, kinds "cubic" and "quadratic", with `Interp1dFill::Extrapolate`; the splines of `bspline::make_interp_bspline` and `make_lsq_bspline`, on which it is built, with `ExtrapolateMode::Extrapolate`; `interpnd::make_interp_nd`, methods `Cubic` and `Quintic`, with `ExtrapolateMode::Extrapolate`)
- **Severity:** low (inaccuracy: relative errors of up to 2.9e-8 at 100 and 2.2e-7 at 1,000 widths of the end interval outside the data); only absurdly far out does it reach the leading digits (2e-4 at 100,000 widths). SciPy loses the same digits
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** points outside the data by about 10 widths of the end interval or more (rarely from 1 width on), with values y far from 0 compared with their changes (from about 1e4 times the spread on). Values inside the data and the other kinds are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-interpolate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::array;
use scirs2_interpolate::spline::{Interp1dFill, interp1d_scipy_with};

fn main() {
    let x = array![0.0, 1.0, 2.5, 4.0, 6.0, 6.01];
    let y = array![5.0, 6.5, 6.1, 7.2, 5.02, 5.0];
    // The same curve moved up: the last interval is 0.01 wide, 9.015 is 300 widths beyond it.
    for offset in [0.0, 1e4, 1e8] {
        for kind in ["quadratic", "cubic"] {
            let fill = Interp1dFill::Extrapolate;
            let f = interp1d_scipy_with(&x.view(), &(&y + offset).view(), kind, None, fill, false).unwrap();
            println!("{kind} +{offset:e}: {:?}", f(&array![9.015].view()).unwrap()[0]);
        }
    }
    // A straight line, 1000 + x, far beyond its four points.
    let (x, y) = (array![0.0, 1.0, 2.0, 3.0], array![1000.0, 1001.0, 1002.0, 1003.0]);
    let f = interp1d_scipy_with(&x.view(), &y.view(), "cubic", None, Interp1dFill::Extrapolate, false).unwrap();
    println!("line: {:?}", f(&array![1003.0, 100003.0].view()).unwrap().to_vec());
}
```

Output:

```text
quadratic +0e0: -4.2814301562695265
cubic +0e0: 0.2357609270107911
quadratic +1e4: 9995.718569842345
cubic +1e4: 10000.235760928834
quadratic +1e8: 99999995.71856773
cubic +1e8: 100000000.23578721
line: [2003.0000259411754, 101019.55444478989]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `interp1d` |
|---|---|---|---|
| cubic, y + 1e4, x = 9.015 | 10000.235760928834 | 10000.235760926307927 | 10000.23576092883 (also wrong) |
| cubic, y + 1e8, x = 9.015 | 100000000.23578721 | 100000000.23576778739 | 100000000.23578763 (also wrong) |
| quadratic, y + 1e8, x = 9.015 | 99999995.71856773 | 99999995.718573811158 | 99999995.71856761 (also wrong) |
| line, x = 1003 | 2003.0000259411754 | 2003 | 2003.0000457763672 (also wrong) |
| line, x = 100003 | 101019.55444478989 | 101003 | 101024.0 (also wrong) |

Second opinion where SciPy is wrong too: the same curve without the offset, where crate and SciPy agree with mpmath to 11 digits,
and the exact values of the line.

## Fix

Part 131 (2026-12-29), in [the scirs2-interpolate patch](../fixes/scirs2-interpolate/0001-Fix-splines-Clough-Tocher-RectBivariateSpline-and-ne.patch), held, not submitted (rule 8). Outside the data de Boor's algorithm runs on the differences of the coefficients from the smallest one of its window. The weights add up to one, so nothing else changes, and the common part no longer cancels.
That alone leaves the rounding error of the coefficients, which are as large as the ordinates. So `make_interp_bspline` and `make_lsq_bspline` also solve for the residuals, y minus the curve formed from differences, and keep what comes out as a second part of each coefficient, used only outside the data (a step of iterative refinement; Higham, Accuracy and Stability of Numerical Algorithms, chapter 12, whose result is not added but kept).
The splines on grids do the same in each axis. All 8 points of this finding pass, on `interp1d_extrapolate` (3), `lsq_spline_extrapolate` (2), `univariate_spline_extrapolate` (1) and `interpn_extrapolate` (2), worst error 6.1e-16 ([reports/scirs2-interpolate-fix-0.1.0.md](../reports/scirs2-interpolate-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; `numpy.random.default_rng(13111 + the sum of the letters' codes of the dataset's name)`, true values by the routes of the datasets, tolerance 1e-13): 420 cubic and quadratic curves of `interp1d`, the release wrong at 268, the fix at none (worst 4.1e-14); 210 interpolating splines of degree 1 to 5, 92 and none (1.1e-15); 210 least-squares ones, 43 and none (3.6e-15); 160 grids in one to three dimensions, 52 and none (8.6e-16).

What changes for users: only values outside the data, `BSpline::evaluate` in all its forms and what is built on it (`interp1d_scipy_with`, `make_interp_nd`, the multiscale and smoothing splines). An interpolating spline of 100 points takes 13 instead of 9.5 microseconds to make, a point outside 59 instead of 42 nanoseconds.
Derivatives and integrals use the rounded coefficients as before: values far from zero still cost them digits outside the data (an antiderivative was off by up to 1.5e-10 in 77 of 240 cases, with the release by 5.4e-10 in 99). That is for part 140.

## Notes

- Root cause: the spline is a sum of B-splines whose coefficients are of the size of y. `de_boor_eval` (`src/bspline_modules/core.rs:947`)
  combines them with weights alpha and 1 - alpha; inside the data these lie between 0 and 1, far outside they grow like the distance and have opposite
  signs, so y cancels in each of the two or three rounds. SciPy's `BSpline` does the same. Lead, supported by the work-around below: without the offset nothing is lost.
- Checklist step 2 (part 106): `_mp_interp1d` in `reference/rsv_reference/functions.py` (exact fractions), tested in `reference/tests/test_functions.py` against the
  splines as sums of truncated powers, solved with row exchanges, for the quadratic one with its breaks halfway between the data points. Every point agrees to 45 digits.
- On `interp1d_extrapolate` 3 of 240 points fail (`INTERP1D_EXTRAPOLATE` in `crates/check-scirs2-interpolate/src/expected.rs`), all cubic with y + 1e4 or y + 1e8, by up to 1.6e-12
  of the scale; SciPy fails the same 3. All 240 points of `interp1d`, inside the data, pass, all nine kinds.
- Off-grid (scratch scans, not committed, rule 6; 600 curves of 4 to 15 points per kind, half of them rising, both sides at 1, 10, 100 or 1,000 widths of the end interval; crate /
  SciPy wrong): cubic (`numpy.random.default_rng(10604)`) 0 / 0 of 120 with y as drawn, 1 / 1 with y + 100, 75 / 76 with y + 1e4, 91 / 92 with y + 1e6, 84 / 85 with y + 1e8; quadratic (seed 10605) 0 / 0,
  0 / 0, 72 / 67, 60 / 64 and 66 / 67.
- **Work-around:** subtract y[0] from all y first and add it to the result: none of the 1,200 is wrong then (worst 1.9e-14). Or, for the cubic,
  `scipy_complete_parity::SciPyCubicSpline`, which is right at every point of `cubic_spline_extrapolate`.
- **Extended in part 107** to the B-splines themselves, same cause: `make_lsq_bspline` fails 2 of 72 points of `lsq_spline_extrapolate` (y + 1e4 and y + 1e8, up to 3.9e-13 of the scale) and `make_interp_bspline` 1 of 53 of
  `univariate_spline_extrapolate` (y + 1e8, 8.3e-13); SciPy fails the same three. Inside the data none is wrong for this reason. Off-grid, 150 curves each of 8 to 19 points, degree 1 to 5, at 0.5, 3 and 20 widths of
  the end interval and half the range on both sides, crate / SciPy wrong: least squares (`numpy.random.default_rng(10702)`) 0 / 0 with y as drawn and with y + 100, 84 / 86 with y + 1e4, 85 / 92 with y + 1e6,
  88 / 95 with y + 1e8 (worst 7.8e-9); interpolating (seed 10703) 0 / 0, 0 / 0, 106 / 118, 113 / 118 and 111 / 122 (worst 4.4e-9). With y[0] subtracted first and added to the result none of the 900 is wrong.
- On grids (part 110): `make_interp_nd` loses digits in the same way. The curve above at 9.015 with y + 1e8 gives 100000000.23577332 with `Cubic` (true 100000000.23576778739) and 100000050.35746908 with `Quintic` (true 100000050.35745906946); mpmath by `_mp_interpn`, tested against
  cardinal splines from truncated powers. On `interpn_extrapolate` 2 of 47 points fail (`INTERPN_EXTRAPOLATE` in the same file); SciPy's `interpn`, whose iterative solver stops at 1e-6, is far worse there. Scan (Rust `StdRng`, seed 11016, 100 random grids in two dimensions): with
  values + 1e4 the cubic is wrong for 67 at 3 widths outside and for all at 10; the quintic for 39 at 1 width and 95 at 3; both linear methods never. Inside the grid all 53 points of `interpn` pass.
- Gap-map rows `scipy.interpolate.interp1d`, `scipy.interpolate.interpn`, `scipy.interpolate.LSQUnivariateSpline` and `scipy.interpolate.make_interp_spline`. Nothing was sent to the crate's authors.
