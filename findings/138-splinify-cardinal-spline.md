# 138: splinify cardinal_spline fails when u starts at 0 and silently drops the last knot

- **Crate / version:** splinify 0.2.2 (`ParameterSplineCurveFit::cardinal_spline`, the least-squares curve on knots dt apart, and `SplineCurveFit::cardinal_spline`, the same for a function y(x); built with dierckx-sys 0.1.1 and gfortran 13.3)
- **Severity:** high (in a scan, 11% of the fits silently use one knot fewer than documented, moving the curve by up to 4.6e-4; another 30% return an error although the documented fit exists)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** the documentation promises knots dt apart, at multiples of dt, inside the range of the parameter u. Four input patterns break it:
  - u(1) equal to 0 or to a negative multiple of dt, or u(m) equal to 0 or to a negative multiple of dt: the first or last knot lands on the end of the range and Dierckx refuses the knots (`FitError(53)`, displayed as "unknown error"). This includes u in [0, 1], SciPy's default parameter range.
  - Exactly one multiple of dt inside the range: `FitError(205)`, "spacing too large", although a fit with one knot exists.
  - Any range: the knots are built by adding dt repeatedly, and the running sum can pass the last multiple of dt, which is then dropped. The fit is the right least-squares fit for the knots it used, but it has one knot fewer than documented.
  - u(m) a positive multiple of dt: the running sum can stay just below u(m), and a knot within rounding of the end is added.

  The interpolating, smoothing and closed-curve fits of splinify are right (gap-map row `scipy.interpolate.splprep`, part 66).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add splinify@=0.2.2   (needs gfortran)
// cardinal_spline: least-squares cubic curve with knots at the multiples of dt inside (u(1), u(m))
use splinify::CubicSplineFit2D;
fn main() {
    let m = 30;
    for (u0, u1, dt) in [(0.0, 1.0, 0.1), (0.05, 0.95, 0.1), (-1.0, 1.0, 0.25), (0.05, 0.95, 0.5), (0.063, 1.517, 0.1)] {
        let u: Vec<f64> = (0..m).map(|i| u0 + (u1 - u0) * i as f64 / (m - 1) as f64).collect();
        let xy: Vec<f64> = u.iter().flat_map(|&s| [(3.0 * s).cos(), (4.0 * s).sin()]).collect();
        let fit = CubicSplineFit2D::new(u.clone(), xy).unwrap();
        match fit.cardinal_spline(dt) {
            Ok(s) => println!("u in [{u0}, {u1}], dt {dt}: ok, interior knots {:?}", &s.t[4..s.t.len() - 4]),
            Err(e) => println!("u in [{u0}, {u1}], dt {dt}: Err({e}) {e:?}"),
        }
    }
    let fit = CubicSplineFit2D::new(vec![0.0, 0.25, 0.5, 0.75, 1.0], vec![0.0; 10]).unwrap();
    let r = std::panic::catch_unwind(|| fit.u());
    println!("u() on a fresh fit: {}", if r.is_err() { "panics" } else { "ok" });
}
```

Output:

```text
u in [0, 1], dt 0.1: Err(unknown error) FitError(53)
u in [0.05, 0.95], dt 0.1: ok, interior knots [0.1, 0.2, 0.30000000000000004, 0.4, 0.5, 0.6, 0.7, 0.7999999999999999, 0.8999999999999999]
u in [-1, 1], dt 0.25: Err(unknown error) FitError(53)
u in [0.05, 0.95], dt 0.5: Err(cardinal spline spacing too large: select smaller interval) FitError(205)
u in [0.063, 1.517], dt 0.1: ok, interior knots [0.1, 0.2, 0.30000000000000004, 0.4, 0.5, 0.6, 0.7, 0.7999999999999999, 0.8999999999999999, 0.9999999999999999, 1.0999999999999999, 1.2, 1.3, 1.4000000000000001]

thread 'main' panicked at .../splinify-0.2.2/src/concur.rs:111:36:
range end index 13 out of range for slice of length 5
u() on a fresh fit: panics
```

The last fit stops at 1.4; the documented knots go on to 1.5.

## Expected

The curve (x, y) of the same program's data (m = 30, cubic), least squares on the documented knots.

| Input | Crate | mpmath (true value) | SciPy `splprep(task=-1)` on the documented knots |
|---|---|---|---|
| u in [0, 1], dt 0.1, at u = 0.5 | `FitError(53)` | (0.07073801774491294, 0.9093316145439725) | (0.07073801774491298, 0.9093316145439722) |
| u in [-1, 1], dt 0.25, at u = 0.5 | `FitError(53)` | (0.07072890786807474, 0.9108338101067035) | (0.07072890786807466, 0.9108338101067037) |
| u in [0.05, 0.95], dt 0.5 (one knot, 0.5), at u = 0.5 | `FitError(205)` | (0.07086831172574129, 0.9138784478251962) | (0.07086831172574135, 0.9138784478251967) |
| u in [0.063, 1.517], dt 0.1, at u = 1.45 | (-0.35450679854475853, -0.46459265358662777), 14 knots | (-0.35450123533554373, -0.4645699479324687), 15 knots | (-0.3545012353355436, -0.4645699479324686) |

mpmath: the least-squares fit on the documented knots (the multiples of dt strictly inside
(u(1), u(m))), normal equations solved at 50 digits; the same doubles at 100. SciPy is
within 4e-16 of it (normwise) on every row. On the knots it did use, the crate's fit is
right: 3 other `cardinal_spline` cases with valid knots agree with mpmath to 2.2e-15.

## Notes

- Root cause, `src/concur.rs` (`cardinal_spline`, lines 215-245):
  - Line 217, `tb = ((u[0] * (1 + EPSILON)) / dt).ceil() * dt`, and line 218, the same with
    `(1 - EPSILON)` and `floor` for `te`: nudging u(1) up by a relative EPSILON keeps it
    inside the range only when u(1) > 0. At 0 nothing moves, and for negative u(1) the
    nudge goes the wrong way, so `tb` = u(1); the same holds for `te` at u(m) <= 0. Dierckx's
    knot check (`fpched`, ier = 53) then refuses the knots.
  - Line 220, `if n == 0 { return Err(FitError(205)) }` with n = round((te - tb) / dt): one
    knot inside gives n = 0 and an error.
  - Lines 224-232: the knots are a running sum `*s += dx` kept while `t <= te`. Rounding in
    the sum can make the last term exceed `te` (dropped knot) or stay just below an end
    that is itself a multiple of dt (extra knot within rounding of u(m)). The computed n is
    not used to fix the count.
  - Codes 11 to 24 and 51 to 55 (dierckx-sys splits Dierckx's ier = 10 into these) have no
    text in `FitError`'s `Display` (`src/lib.rs:82`), so the refusal reads "unknown error".
  - Also found: `ParameterSplineCurveFit::u()` and `xn()` (lines 109-119) slice the input
    with the knot count n (`self.u[0..self.n]`), which is larger than the number of points,
    so both panic. They are accessors, not part of the fit.
- `SplineCurveFit::cardinal_spline` (`src/curfit.rs`, part 107) has the same code without the nudge by EPSILON, so it is refused (`FitError(33)`) also when x starts at a positive multiple of dt, such as [0.1, 0.95] with
  dt = 0.1, and it adds a knot within rounding of the end for [0.05, 1]. It drops the last knot for [0.063, 1.517] too.
- Checklist step 2 (part 107): `_mp_knots_spline` in `reference/rsv_reference/functions.py` (exact fractions), tested in `reference/tests/test_functions.py` against truncated powers at every point of `splprep_knots`. It
  gives the four values of the table above again, the same at 50 and 100 digits. The program above was run again on 2026-12-24 with the same output.
- On `splprep_knots` (part 107, run from a scratch project because the crate needs gfortran, answer 13 in `docs/status.md`): 15 of the 21 points whose knots are multiples of a step are wrong. 9 are refused with `FitError(53)`
  (u in [0, 1], [-1, 1] and [-2.5, 0.3]), 3 with `FitError(205)` (one knot), and 3 silently miss the last knot ([0.063, 1.517]), which moves the curve by 5.9e-4 to 2.5e-2 of its size. The other 6 are
  right to 6.5e-16. So are its interpolating and polynomial curves on `splprep` (28 of 28) and its smoothing curves on `splprep_smooth` (12 of 12).
- Since part 125 `crates/check-splinify` runs this on every pull request, in a CI job of its own that installs gfortran. It gives the numbers above again for `ParameterSplineCurveFit`. New there: `SplineCurveFit`, one coordinate at a
  time, is wrong at the same 15 of the 21 points (12 refused with `FitError(33)` or `FitError(205)`, 3 short of a knot by the same amounts), and at all 20 points of `lsq_spline` whose knots are the multiples of 2 (or 2e-160 to 2e160) inside the range:
  their x starts and ends at a multiple of the step (0 to 10, and 134217728 to 134217738), so every one is refused with `FitError(33)`.
- What to use instead: scirs2-interpolate `make_lsq_bspline` for each coordinate, with the knots written as j dt; it is right at all 21.
- Off-grid (scratch scan, splitmix64 seed 66, 20,000 cubic 2-D fits, m = 60 points of
  (cos u, sin 2u)): dt drawn from {0.1, 0.125, 0.2, 0.25, 0.5, 1}; u(1) a multiple j dt with
  j uniform in -20..20 half the time, else U(-5, 5); u(m) = u(1) + dt U(1.5, 12), set to a
  multiple of dt a quarter of the time. Result: 11,550 right; 5,595 `FitError(53)` (every
  one with u(1) or u(m) zero or a negative multiple of dt); 454 `FitError(205)` (exactly
  one knot inside); 2,276 one knot short; 125 one extra knot (u(m) a positive multiple of
  dt). For 300 of the short fits, the crate's curve differs from the documented-knot fit
  (SciPy `splprep(task=-1)`) by 2.5e-8 to 4.6e-4 normwise, median 1.8e-5, above 1e-6 in 93%.
- Severity: high because the one-knot-short fits are silent; the error cases alone would
  be medium. The owner can reopen this.
- splinify (MIT OR Apache-2.0) binds the Fortran Dierckx library through dierckx-sys; it
  does not build without gfortran. Nothing was copied from it here.
- Gap-map row `scipy.interpolate.splprep` (wrong).
