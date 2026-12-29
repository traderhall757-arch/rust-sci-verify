# 109: scirs2-integrate nquad and cubature apply one fixed rule per axis and always report convergence

- **Crate / version:** scirs2-integrate 0.6.6 (`cubature::nquad`, the match for SciPy's `dblquad`, and `cubature::cubature`, which it calls; `CubatureOptions`)
- **Severity:** high (silently wrong: errors from 1e-9 up to a factor of 10, always with `converged = true`)
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft since part 63c, 2026-12-11)
- **Affected inputs:** (1) Finite ranges: every integrand that a 7 x 7 Gauss-Legendre rule does not resolve: waves (cos(w(x + y)) on [0, 1]^2 from w about 5.3 up),
  peaks and bell curves narrower than about the range, square roots, singular edges, |x - y|. Polynomials up to degree 13 in each variable and slowly varying functions are right. (2) Infinite ranges
  (`cubature`): every integral tried, by 1.6e-4 for e^-x on [0, inf). The tolerances have no effect on the value, and the returned `abs_error` is about 2.2e-16 |I| whatever the true error.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6
use scirs2_integrate::cubature::{cubature, nquad, Bound, CubatureOptions};

fn main() {
    let opts = || Some(CubatureOptions { abs_tol: 1e-10, rel_tol: 1e-10, ..Default::default() });
    let show = |name: &str, r: scirs2_integrate::cubature::CubatureResult<f64>| {
        println!("{name}: value={:?} abs_error={:.1e} converged={} n_evals={}", r.value, r.abs_error, r.converged, r.n_evals);
    };
    let unit = [(0.0, 1.0), (0.0, 1.0)];
    show("cos(20x+10y)", nquad(|a: &[f64]| (20.0 * a[0] + 10.0 * a[1]).cos(), &unit, opts()).unwrap());
    show("1/sqrt(xy)", nquad(|a: &[f64]| 1.0 / (a[0] * a[1]).sqrt(), &unit, opts()).unwrap());
    show("gauss peak", nquad(|a: &[f64]| (-100.0 * ((a[0] - 0.5).powi(2) + (a[1] - 0.5).powi(2))).exp(), &unit, opts()).unwrap());
    show("|x-y|", nquad(|a: &[f64]| (a[0] - a[1]).abs(), &unit, opts()).unwrap());
    // One dimension, infinite ranges: 1, sqrt(pi) and pi.
    let half = [(Bound::Finite(0.0), Bound::PosInf)];
    let line = [(Bound::NegInf, Bound::PosInf)];
    show("e^-x on [0, inf)", cubature(|x| (-x[0]).exp(), &half, opts()).unwrap());
    show("e^(-x^2) on the line", cubature(|x| (-x[0] * x[0]).exp(), &line, opts()).unwrap());
    show("1/(1+x^2) on the line", cubature(|x| 1.0 / (1.0 + x[0] * x[0]), &line, opts()).unwrap());
}
```

Output:

```text
cos(20x+10y): value=-0.004908914648181927 abs_error=1.4e-16 converged=true n_evals=49
1/sqrt(xy): value=3.5489723588978976 abs_error=7.9e-16 converged=true n_evals=49
gauss peak: value=0.04630951739793211 abs_error=1.0e-17 converged=true n_evals=49
|x-y|: value=0.32845475768229154 abs_error=7.3e-17 converged=true n_evals=49
e^-x on [0, inf): value=0.9998410997091285 abs_error=2.2e-16 converged=true n_evals=20
e^(-x^2) on the line: value=1.7724025155529726 abs_error=3.9e-16 converged=true n_evals=20
1/(1+x^2) on the line: value=3.1353094682826135 abs_error=7.0e-16 converged=true n_evals=20
```

## Expected

| Integral, tolerances 1e-10 | Crate | mpmath (true value) | SciPy `dblquad` or `quad`, same tolerances |
|---|---|---|---|
| cos(20x + 10y) on [0, 1]^2 | -0.004908914648181927 | -0.0079262045857532226 | relative error 1.5e-15 |
| 1 / sqrt(xy) on [0, 1]^2 | 3.5489723588978976 | 4 | relative error 4.4e-16 |
| exp(-100 ((x - 1/2)^2 + (y - 1/2)^2)) on [0, 1]^2 | 0.04630951739793211 | 0.031415926535801331 | relative error 0 |
| abs(x - y) on [0, 1]^2 | 0.32845475768229154 | 0.3333333333333333 | 0.3333333254252621 (2.4e-8 off) |
| e^-x on [0, inf) | 0.9998410997091285 | 1 | 1.0000000000000002 |
| e^(-x^2) on the real line | 1.7724025155529726 | 1.7724538509055159 | 1.772453850905516 |
| 1 / (1 + x^2) on the real line | 3.1353094682826135 | 3.141592653589793 | 3.141592653589793 |

True values from closed forms (Re[((e^20i - 1)/20i) ((e^10i - 1)/10i)], 4,
(pi/100) erf(5)^2, 1/3, 1, sqrt(pi), pi) at 50 and 100 digits.

## Fix

Part 131 (2026-12-28), in [the scirs2-integrate patch](../fixes/scirs2-integrate/0001-Fix-quad-quad_vec-tanhsinh-cubature-nquad-trapezoid-.patch), held, not submitted (rule 8). `cubature` integrates each dimension adaptively over the ones after it, by the code that `quad` uses (finding 225): the panel with the largest error is split next.
An inner integral is asked for a quarter of the error that the outer one may have, and its error is carried along, so that `abs_error` covers every dimension. Infinite ranges take `x = a + (1 - t) / t`, with infinity at t = 0, where the doubles are dense.
The rule has 21 nodes, or 15 or 7 where `max_evals` is too small for them in every dimension. `max_evals` and `max_recursion_depth` are kept to, and `converged` is true only if the error meets the tolerances. The public signatures stay.
All 24 points of `quad_inf` and all 40 of `dblquad` pass (worst error 1.6e-15 and 3.8e-12 for a requested 1e-10).

Off the grid (scratch scan, `random.Random` seeds 13101 to 13103, true values from the closed forms with mpmath, accuracy 1e-10): 600 integrals over infinite ranges and 480 over rectangles. The release is wrong at 577 and 301, always with `converged = true`, the fix at none.
In 3 to 7 dimensions it is nowhere less accurate than the release on finite ranges.

What changes for users: `nquad` takes 529 evaluations or more for two dimensions instead of 49, so 13 instead of 0.7 microseconds for e^(xy), and 1.1 ms for sqrt(xy), which the release gets wrong by 7e-4. With the default 50,000 evaluations 4 of the 40 points of `dblquad` do not reach 1e-10.
In four and more dimensions the default accuracy of 1.5e-8 is mostly out of reach with 50,000 evaluations, and `converged` is then false; over R^4 a bell curve comes out with an error of 0.5% after 38,000 evaluations, where the release took 160,000 (it did not look at `max_evals`) and was off by 0.01%.

## Notes

- Root cause (`src/cubature.rs`): the rule commented as "7-point Gauss-Kronrod" (line 345)
  is the 7-point Gauss-Legendre rule (346-365), applied once per dimension (loop at 378) with
  no subdivision; the leaf "error" is |f| eps (292), summed with the weights (406), so it
  never measures quadrature error and `converged` is always true (421). The fields
  `max_evals` and `max_recursion_depth` (27, 29) are never read, and `gauss_rule_result`
  (375, 402) is computed but unused. An infinite range gets one 20-point Gauss-Legendre rule after a change of variable, whose nodes are moved inwards by the factors 0.4999 and 0.499 instead of 0.5 (lines 499 and 501),
  so a part of the range is left out as well.
- Checklist step 2 (part 104): the closed forms `_mp_antiderivative` and `_mp_mixed_antiderivative` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against their derivatives, numerical integration at 30 digits
  (one variable), a graded Gauss-Legendre sum in double precision (one and two variables) and known integrals.
- On `dblquad` 22 of 40 points fail and on `quad_inf` (`cubature`) all 24, every one with `converged = true`; lists `NQUAD` and `CUBATURE_INF` in `crates/check-scirs2-integrate/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, tolerances 1e-10, wrong means off by more than 1e-9 relatively), on [0, 1]^2 unless said: seed 10410, 1 + cos(p x + q y), p and q in (0.5, 40): 148 of 150 wrong, median error 1.2%, worst 44%. Seed 10411, bell curves of width 0.1 to 3.2: 47 of 100, by up to 22%.
  Seed 10412, x^m y^n with m, n up to 13: none. Seed 10413, p / (p^2 + x^2 + y^2)^(3/2) on [-1, 1]^2, p from 0.05 to 10: 46 of 60, by up to a factor of 11. Seed 10409, 400 one-dimensional integrals over infinite ranges: all wrong, median error 0.5%, worst a factor of 10.
- The spot check of part 63c (seeds 63 and 64) had 24 cases, none with an `abs_error` that covered the true error; its count of failing waves starts at w about 5.3.
- `nquad` integrates over rectangles only (SciPy's `dblquad` takes curved limits).
- Gap-map row `scipy.integrate.dblquad`. Nothing was sent to the crate's authors.
