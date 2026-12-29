# 225: scirs2-integrate quad takes a function with 20 periods in the range for a constant, and fails at singular ends

- **Crate / version:** scirs2-integrate 0.6.6 (`quad(f, a, b, options)`)
- **Severity:** high (silently wrong: 6e-30 instead of 0.5 with `converged = true`); medium for the errors, and for the stack overflow with a large `max_evals`
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) A function whose period fits into the range 20, 40, 60, ... times, such as sin^2(20 pi x) on [0, 1]. (2) f infinite at an end
  (x^-0.5, ln x at 0): an error after `max_evals` evaluations, or a stack overflow that ends the process when `max_evals` is large (seen at 100,000 on a test thread with a stack of 2 MiB, in a debug build). Other functions are right, but at an accuracy of 1e-10 most of them need far more than the default of 500 evaluations and end with an error until `max_evals` is raised.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6
use scirs2_integrate::quad::{QuadOptions, quad};
use std::f64::consts::PI;

fn main() {
    let opts = |max_evals| Some(QuadOptions { abs_tol: 1e-10, rel_tol: 1e-10, max_evals, ..Default::default() });
    // sin^2 over whole periods of its square: the integral is 1/2.
    let r = quad(|x: f64| (20.0 * PI * x).sin().powi(2), 0.0, 1.0, opts(50_000)).unwrap();
    println!("sin^2(20 pi x): {:?} abs_error {:?} converged {}", r.value, r.abs_error, r.converged);
    let r = quad(|x: f64| (20.0 * PI * x).sin().powi(2), 0.0, 1.0, None).unwrap();
    println!("the same, default options: {:?} converged {}", r.value, r.converged);
    println!("1/sqrt(x): {:?}", quad(|x: f64| x.powf(-0.5), 0.0, 1.0, opts(50_000)).map(|r| r.value));
    println!("x^4, 500 evaluations: {:?}", quad(|x: f64| x.powi(4), 0.0, 1.0, opts(500)).map(|r| r.value));
    println!("1/sqrt(x), no limit:");
    println!("{:?}", quad(|x: f64| x.powf(-0.5), 0.0, 1.0, opts(usize::MAX)).map(|r| r.value));
}
```

Output:

```text
sin^2(20 pi x): 6.259383378217022e-30 abs_error 2.1836140096623685e-30 converged true
the same, default options: 6.259383378217022e-30 converged true
1/sqrt(x): Err(ConvergenceError("Failed to converge after 99200 function evaluations"))
x^4, 500 evaluations: Err(ConvergenceError("Failed to converge after 544 function evaluations"))
1/sqrt(x), no limit:

thread 'main' has overflowed its stack
fatal runtime error: stack overflow, aborting
```

## Expected

| Integral on [0, 1], tolerances 1e-10 | Crate | mpmath (true value) | SciPy `quad`, same accuracy |
|---|---|---|---|
| sin^2(20 pi x) | 6.259383378217022e-30 | 0.5 | 0.49999999999999994 |
| x^-0.5 | error | 2 | 1.9999999999999991 |

## Fix

Part 131 (2026-12-28), in [the scirs2-integrate patch](../fixes/scirs2-integrate/0001-Fix-quad-quad_vec-tanhsinh-cubature-nquad-trapezoid-.patch), held, not submitted (rule 8). `quad` compares the 21 nodes of Kronrod's rule with the 10 of Gauss, which no period hides from, never evaluates f at the ends, and splits the panel with the largest error next.
Next to each end one more sample is compared with the polynomial through the others, because the outermost node leaves 0.4% of the panel unseen. The change that a split makes to the integral counts as an error of its parts.
Where the splits run towards one point the panels shrink faster than by halves, and the rest is integrated in the logarithm of the distance, so that x^-0.9 takes 851 evaluations. `max_evals` is kept to, there is no recursion that could overflow the stack, and infinite limits are an error (the release returns NaN with `converged = true`).
All 97 points of `quad` pass (worst error 4.5e-11 for a requested 1e-10).

Off the grid (scratch scan, `random.Random` seeds 13101 to 13103, true values from the closed forms with mpmath, accuracy 1e-10): 2,550 integrals. The release is wrong or gives an error at 85, 7 of them with `converged = true`; the fix is right at all of them. Asked for 1e-6, 3 of 300 kinks are off by up to 6.7e-6.

What changes for users: fewer evaluations for most functions (e^x on [0, 1] 23, 0.31 instead of 0.65 microseconds; cos(20 x) 69, 1.3 instead of 16), more for sqrt(x) (3.9 instead of 1.4 microseconds). With the default 500 evaluations 22 of the 97 points end with an error at an accuracy of 1e-10; it was 72.
Next to a pole at a point c other than 0 the doubles are too far apart for more than about 8 digits; `quad` returns an error there if more is asked for.

`romberg`, which calls `trapezoid`, gives the same results to rounding (2,000 random integrals, worst error 1.8e-14 before and after).

## Notes

- Root causes in `src/quad.rs`, `adaptive_quad_impl` (line 219): (1) each piece is judged by Simpson's rule on 10 and on 20 equal intervals (lines 232 and 245). All 21 samples are equal where f repeats 20, 40, ... times, so the two agree, as in
  [finding 224](224-numeris-adaptive-simpson.md). (2) f is evaluated at the ends, an infinite sample makes the error infinite or NaN however often the piece is halved, and the halving is a recursion without a limit on its depth: only `max_evals` stops it.
- `max_evals` is compared after both rules have run on a piece, so more evaluations than allowed are made (544 for 500).
- Checklist step 2 (part 104): the closed forms `_mp_antiderivative` and `_mp_mixed_antiderivative` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against their derivatives, numerical integration at 30 digits
  (one variable), a graded Gauss-Legendre sum in double precision (one and two variables) and known integrals.
- On `quad`, checked with `max_evals` 50,000, 7 of 97 points fail: the 6 functions that are infinite at 0 (an error) and the wave with 20 periods (2 instead of 1); list `QUAD` in `crates/check-scirs2-integrate/src/expected.rs`. With the default 500 evaluations and the same accuracy, 72 points end with an error (scratch run).
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, requested accuracy 1e-10, wrong means off by more than 1e-9 relatively): `max_evals` 100,000. 1 + cos(2 pi n x) for n = 1 to 100: wrong for n = 20, 40, 60, 80 and 100. Seed 10405, 1 + cos(p x), p in (0.5, 300): 1 of 300 (p = 251.35, next to 80 pi). Seed 10401, x^p, p in (-0.95, 3): an error for the 73 with p < 0, none wrong. Seeds 10402
  (peaks), 10407 (bell curves) and 10408 (long ranges): none. Seed 10404, steps at c in (0, 1): 14 of 300, by up to 2e-3, where all samples of a piece fall on one side of the jump; SciPy misses 37 of the same 300 for this reason.
- `quad_vec`, `tanhsinh`, `cubature` and `nquad` of the same crate have faults of their own: findings [226](226-scirs2-integrate-quad-vec.md), [227](227-scirs2-integrate-tanhsinh.md) and [109](109-scirs2-integrate-nquad.md).
- Gap-map row `scipy.integrate.quad`, where quadrature is the match (finding 090). Nothing was sent to the crate's authors.
