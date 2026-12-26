# 233: splinify refuses every interpolating linear spline

- **Crate / version:** splinify 0.2.2 (`SplineCurveFit::<1>`, also named `LinearSplineFit`: `interpolating_spline` and `smoothing_spline`; built with dierckx-sys 0.1.1 and gfortran 13.3)
- **Severity:** medium (an error instead of the spline; nothing silently wrong)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** `interpolating_spline` with degree 1, always, whatever the data; `smoothing_spline` with degree 1 when the smoothing factor asks for a knot at every inner data point (32 of 38 random fits close to the data). Degrees 2 to 5 and the curves of `ParameterSplineCurveFit` (degree 1 included) are not affected.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add splinify@=0.2.2
// needs gfortran
use splinify::{CubicSplineFit, LinearSplineFit};

fn main() {
    let (x, y) = (vec![0.0, 1.0, 2.0, 3.0, 4.0], vec![0.0, 1.0, 0.0, 1.0, 0.0]);
    let linear = LinearSplineFit::new(x.clone(), y.clone()).interpolating_spline();
    println!("linear, through the points: {:?}", linear.map(|s| s.evaluate(&[0.5, 1.5]).unwrap()));
    let linear = LinearSplineFit::new(x.clone(), y.clone()).smoothing_spline(0.01);
    println!("linear, within 0.01 rms:    {:?}", linear.map(|s| s.evaluate(&[0.5, 1.5]).unwrap()));
    let cubic = CubicSplineFit::new(x, y).interpolating_spline();
    println!("cubic, through the points:  {:?}", cubic.map(|s| s.evaluate(&[0.5, 1.5]).unwrap()));
}
```

Output:

```text
linear, through the points: Err(FitError(17))
linear, within 0.01 rms:    Err(FitError(1))
cubic, through the points:  Ok([1.1249999999999996, 0.37499999999999944])
```

## Expected

| Input (points (0, 0), (1, 1), (2, 0), (3, 1), (4, 0)) | Crate | mpmath (true value) | SciPy `UnivariateSpline(k=1)` |
|---|---|---|---|
| through the points, at 0.5 and 1.5 | `FitError(17)`, "unknown error" | 0.5, 0.5 | 0.5, 0.5 |
| within 0.01 rms (s = 5e-4), at 0.5 and 1.5 | `FitError(1)`, "out of storage space" | not computed (any curve with that residual sum is right; answer 14 in `docs/status.md`) | 0.49627559, 0.50185688 |

## Notes

- Root cause, confirmed: `SplineCurveFit` (`src/curfit.rs`, lines 40 and 66) gives Dierckx's `curfit` room for `m * K + 1` knots. A spline through m points has m + K + 1 knots, as the
  comment in `curfit.f` says, so for K = 1 one is missing, and `curfit` refuses with ier = 10 (17 in dierckx-sys's numbering). For K = 2 to 5 the room is enough whenever m > K. A
  copy with `m + K + 1` in both lines returns [0.5, 0.5] and [0.4962755890885453, 0.501856884772756] in the program above, SciPy's values.
- Checklist step 2 (part 107): `_mp_smoothing_spline` in `reference/rsv_reference/functions.py` (exact fractions), tested in `reference/tests/test_functions.py` against truncated powers
  at every point; the knots are compared with SciPy's.
- On the datasets, run from a scratch project because splinify needs gfortran (answer 13 in `docs/status.md`): all 10 points of `univariate_spline` with k = 1 and s = 0 and 2 of the 30 points of
  `univariate_spline_smooth` (both k = 1) are refused. The other 43 points with s = 0 are right (worst 1.9e-15). It also refuses the 10 points with repeated x, which its error text documents (x
  must increase; SciPy's newer FITPACK allows it for s > 0): not counted.
- Since part 125 `crates/check-splinify` runs both datasets on every pull request (a CI job of its own installs gfortran), with these 12 points as expected failures.
- Off-grid (scratch scans, not committed, rule 6): waves at 3 to 59 uneven steps, `interpolating_spline`: K = 1 refused at all 57 sizes, K = 2 to 5 at none of 222. Smoothing close to the data
  (`numpy.random.default_rng(10704)`, 200 fits of 15 to 39 points): `FitError(1)` at 32 of the 38 with K = 1 and at none of the others.
- Work-around: `LinearSplineFit1D` (`ParameterSplineCurveFit::<1, 1>`), whose room for knots is large enough.
- Gap-map rows `scipy.interpolate.UnivariateSpline` and `InterpolatedUnivariateSpline` (splinify is named there as another crate). Nothing was sent to the crate's authors.
