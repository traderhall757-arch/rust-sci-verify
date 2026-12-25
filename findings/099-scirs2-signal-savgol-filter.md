# 099: scirs2-signal savgol_filter is wrong, fails or panics for most window and order choices

- **Crate / version:** scirs2-signal 0.6.6 (`savgol_filter`, built with `default-features = false`)
- **Severity:** high (silently wrong: for example 0.35 instead of 1 when smoothing constant data)
- **Status:** approved (Claude, checklist complete, 2026-12-14; part 85 added the `savgol_filter` dataset and its tested route; drafted in the part 63b spot check, 2026-12-11)
- **Affected inputs:** every combination checked except deriv > polyorder (output zeros) and polyorder = window - 1 (the identity filter): wrong values for polyorder 2 and the hard-coded (5, 2) and (11, 2) taps, `Err("Matrix is singular")` for most other (window, polyorder), panics for polyorder 1, `delta` ignored, and wrong values from the padded modes (mirror, wrap, nearest, constant) including the sign of odd derivatives.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-signal@=0.6.6 --no-default-features
use scirs2_signal::savgol_filter;

fn main() {
    let ones = vec![1.0f64; 20];
    let ramp: Vec<f64> = (0..20).map(|i| i as f64).collect();
    // 1) constant input through a 9-point quadratic smoother: SciPy gives 1.0 everywhere
    let y = savgol_filter(&ones, 9, 2, None, None, Some("nearest"), None).unwrap();
    println!("(9,2) nearest, x=1: y[10] = {}", y[10]);
    // 2) 5-point quadratic smoother on a ramp: SciPy gives x exactly (10.0); hard-coded 8-digit taps
    let y = savgol_filter(&ramp, 5, 2, None, None, None, None).unwrap();
    println!("(5,2) interp, x=t: y[10] = {:.17}", y[10]);
    // 3) first derivative of a ramp with 'nearest' padding: SciPy gives +1.0
    let y = savgol_filter(&ramp, 5, 2, Some(1), None, Some("nearest"), None).unwrap();
    println!("(5,2,deriv=1) nearest, x=t: y[10] = {}", y[10]);
    // 4) same with delta = 0.25: SciPy gives 4.0 (delta ignored by the hard-coded taps)
    let y = savgol_filter(&ramp, 5, 2, Some(1), Some(0.25), None, None).unwrap();
    println!("(5,2,deriv=1,delta=0.25) interp, x=t: y[10] = {}", y[10]);
    // 5) wrap padding with the 5-point quadratic: SciPy y[0] uses x[18], x[19] on the left
    let y = savgol_filter(&ramp, 5, 2, None, None, Some("wrap"), None);
    println!("(5,2) wrap: {:?}", y.map(|v| v[0]));
    // 6) general window/order: Err
    println!("(7,3) interp: {:?}", savgol_filter(&ramp, 7, 3, None, None, None, None).map(|v| v[10]));
    // 7) (3,1): panic
    let r = std::panic::catch_unwind(|| savgol_filter(&ramp, 3, 1, None, None, None, None));
    println!("(3,1): {}", if r.is_err() { "PANIC" } else { "returned" });
}
```

Output:

```text
(9,2) nearest, x=1: y[10] = 0.3506493506493506
(5,2) interp, x=t: y[10] = 9.99999989999999883
(5,2,deriv=1) nearest, x=t: y[10] = -1.0000000000000004
(5,2,deriv=1,delta=0.25) interp, x=t: y[10] = 1.0000000000000004
(5,2) wrap: Ok(0.5142857000000001)
(7,3) interp: Err(ComputationError("Matrix is singular and no direct formula is available for this filter configuration"))
(3,1): PANIC
```

## Expected

| Input (window, polyorder, deriv, mode) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (9, 2, 0, nearest), x = 1 | 0.3506493506493506 | 1 | 0.9999999999999986 |
| (5, 2, 0, interp), x = t, y[10] | 9.99999989999999883 | 10 | 9.999999999999995 |
| (5, 2, 1, nearest), x = t | -1.0000000000000004 | 1 | 1.0000000000000038 |
| (5, 2, 1, interp), delta 0.25 | 1.0000000000000004 | 4 | 4.000000000000015 |
| (5, 2, 0, wrap), y[0] | 0.5142857000000001 | 180/35 = 5.142857... | 5.142857142857137 |
| (7, 3, 0, interp) | Err | 10 | 10.000000000000007 |
| (3, 1, 0, interp) | panic | 10 | 10.000000000000002 |

mpmath: the exact least-squares Savitzky-Golay coefficients (fractions, equal to an mpmath
`lu_solve` at 50 and 100 digits) applied with SciPy's mode definitions (`ndimage.convolve1d`
extension; `interp` = exact polynomial fit of the edge windows).

## Fix

Milestone 12, part 113 (2026-12-24): [the scirs2-signal patch](../fixes/scirs2-signal/0001-Fix-hilbert-windows-detrend-savgol-resampling-filter.patch), held, not
submitted (rule 8). `savgol_coeffs` computes the weights for every window, order,
derivative, spacing and position from the polynomials that are orthonormal on the
window's samples (Gram-Schmidt done twice: Forsythe 1957; their derivatives at other
points by the same steps: Brubeck, Nakatsukasa and Trefethen 2021), and the edges of
the mode interp are evaluated with the same polynomials, so no table and no system of
equations is left. The other modes convolve and extend the signal as
`scipy.ndimage.convolve1d` does, also a signal shorter than the window. Fixed in full: checked as
`scirs2_signal_fix::savgol::savgol_filter` ([reports/scirs2-signal-fix-0.1.0.md](../reports/scirs2-signal-fix-0.1.0.md)),
all 70 points pass (60 failed), worst 5.3e-16; the weights of `savgol_coeffs`, applied by the
definition, pass them too (worst 4.7e-16).

Off-grid (scratch scan, numpy `default_rng(11301)` and `(11302)`), judged as the
dataset judges, against its exact fractions: 1,800 random signals of 1 to 59 samples,
odd windows up to 31, orders up to 24, derivatives 0 to 3, spacing 1 or random, all five modes:
the release is wrong at 1,339 (680 wrong values, 602 `Err`, 33 panics and 24 results
of another length), the fix at none (worst 2.6e-14, at window 11 and order 9). SciPy, whose
least squares loses digits, is beyond the tolerance at 524 of them (up to 1.6e-10 off at orders up
to 6, and wrong at the highest). `savgol_coeffs` by itself, 300 random cases with
`pos` anywhere in the window (`default_rng(11303)`): the release is wrong at 288, the
fix at none (worst 2.6e-15 of the largest weight).

Not in the patch: even windows, which SciPy allows and the crate still refuses.

## Notes

- Root causes (`src/savgol.rs`): hard-coded 8-digit (5, 2, 0) taps at lines 78-86 and
  240-252 (for example -0.08571429 for -3/35), (5, 2, 1) taps at 90 and 255 that ignore
  `delta`, 3-digit (11, 2, 0) taps at 96 and 264 (1.2e-3 error); a polyorder-2 "formula"
  branch at 100-151 with the wrong normalisation for windows other than 5 and constant
  second-derivative taps (151); `solve_lstsq` forms the normal equations the wrong way round
  (`at.dot(&a)`, line 270), giving a singular window x window matrix; the fallback indexes
  `b[2]` (290) with polyorder 1, hence the panic; the padded modes correlate instead of
  convolve (874, wrong sign for odd derivatives), mirror the right pad in reversed order
  (836), wrap the left pad from x[0..h] (818), and pad short signals with zeros.
- Off-grid (scratch scan, `default_rng(20261211)`): 300 configurations, odd window 3-25,
  polyorder 0-8, deriv 0-3, delta 1 or random, random mode, n = 50: 121 `Err`, 6 panics,
  109 errors above 1e-6, 1 inaccurate, 63 within the allowance (max(1e-13, 4 x SciPy)); the 63
  are the zero and identity cases named above.
- Gap-map row `scipy.signal.savgol_filter` (wrong).
- Seen in part 113: with mode wrap and a signal shorter than half the window the release
  returns fewer values than it got (2 for the signal [1, 2, 3] with window 9 and order 2).
- The crate has a second Savitzky-Golay filter, `parallel_savgol_filter` of `parallel_filtering_v2`, whose result is half a
  window late: [finding 255](255-scirs2-signal-parallel-savgol.md), fixed in part 143.
- Dataset (part 85): `reference/data/savgol_filter.jsonl`, 11 (window, polyorder, deriv,
  delta) configurations in all five modes on 21 decimals, plus three on a ramp (70 points).
  The crate fails 60: every one of the causes above shows, and also the identity filter
  (5, 4) in interp mode, whose edge fit is about 2e-8 off (outside interp it passes). The
  10 that pass: deriv 3 > polyorder 2 (zeros), (5, 4) outside interp, and the first
  derivative of the ramp in interp mode.
- Dataset (part 120): `reference/data/savgol_filter_high.jsonl`, 21 points in mode interp with windows up to 101 samples and degrees up to 7. The crate fails 19,
  9 with `Err("Matrix is singular ...")` and 10 with wrong values, for example 1.27 where the smoothed value is 0.15 at (31, 2, 0); only the two derivatives above the degree (zeros) pass. List `SAVGOL_FILTER_HIGH`.
  The held patch is right at all 21, worst 1.05e-15, where SciPy is wrong at 9.
- Arbiter route (checklist step 2): exact Fraction least-squares weights (Gauss-Jordan
  inverse of the normal equations) applied with SciPy's mode definitions;
  `test_savgol_weights_match_mpmath_least_squares_and_reproduce_polynomials` checks the
  weights against `mpmath.qr_solve` and that they reproduce polynomials up to polyorder,
  `test_savgol_extensions_follow_ndimage` checks the padding against `ndimage.convolve1d`,
  and `test_filtering_findings_fail_rule_c` checks that the crate's (5, 2) taps fail at the
  dataset's scale. Second opinion (step 3): SciPy is within 2^-48 of max(|r|, s) at every
  point (`test_filtering_scale_bounds_scipy`).
