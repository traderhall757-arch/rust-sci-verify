# 226: scirs2-integrate quad_vec subdivides the interval with the smallest error, so it does not converge

- **Crate / version:** scirs2-integrate 0.6.6 (`quad_vec::quad_vec(f, a, b, options)`, checked with one element)
- **Severity:** medium (wrong values, but with `success = false` and a large error estimate)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** everything that one Gauss-Kronrod rule on the whole range does not resolve: 1/x on [1, 100], |x - 0.3|, waves with more than about 10 periods, peaks,
  long ranges, singular ends. More intervals (`limit`) do not help. Smooth functions on short ranges are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::arr1;
use scirs2_integrate::quad_vec::{QuadVecOptions, quad_vec};

fn main() {
    for limit in [50, 1000, 4000] {
        let opts = || Some(QuadVecOptions { epsabs: 1e-10, epsrel: 1e-10, limit, ..Default::default() });
        let r = quad_vec(|x| arr1(&[1.0 / x]), 1.0, 100.0, opts()).unwrap();
        println!("1/x on [1, 100], {limit} intervals: {:?} error {:.1e} success {}", r.integral[0], r.error[0], r.success);
        let r = quad_vec(|x: f64| arr1(&[(x - 0.3).abs()]), 0.0, 1.0, opts()).unwrap();
        println!("|x - 0.3| on [0, 1], {limit} intervals: {:?} error {:.1e} success {}", r.integral[0], r.error[0], r.success);
    }
}
```

Output:

```text
1/x on [1, 100], 50 intervals: 4.605200596432662 error 5.2e0 success false
|x - 0.3| on [0, 1], 50 intervals: 0.29007922071130693 error 9.3e-3 success false
1/x on [1, 100], 1000 intervals: 4.605200596432662 error 5.2e0 success false
|x - 0.3| on [0, 1], 1000 intervals: 0.290079220711307 error 9.3e-3 success false
1/x on [1, 100], 4000 intervals: 4.605200596432664 error 5.2e0 success false
|x - 0.3| on [0, 1], 4000 intervals: 0.29007922071130693 error 9.3e-3 success false
```

## Expected

| Integral, accuracy 1e-10, 1000 intervals | Crate | mpmath (true value) | SciPy `quad`, same accuracy |
|---|---|---|---|
| 1/x on [1, 100] | 4.605200596432662 | 4.605170185988092 | 4.605170185988092 |
| abs(x - 0.3) on [0, 1] | 0.290079220711307 | 0.29 | 0.2899999999999998 |

## Fix

Part 131 (2026-12-28), in [the scirs2-integrate patch](../fixes/scirs2-integrate/0001-Fix-quad-quad_vec-tanhsinh-cubature-nquad-trapezoid-.patch), held, not submitted (rule 8). `quad_vec` uses the code of `quad` (finding 225) with its own rule, norm and limit: the subinterval with the largest error is split next. The breakpoints may lie in any order, and work for a range from a larger to a smaller limit.
The error that `QuadRule::Trapezoid` reports is now the difference between its 14 steps and every other point.
All 97 points of `quad` pass (worst error 3.2e-11 for a requested 1e-10) with at most 40 subintervals, so that the default limit of 50 is enough.

Off the grid (scratch scan, `random.Random` seeds 13101 to 13103, true values from the closed forms with mpmath, accuracy 1e-10): 2,550 integrals, 200 subintervals. The release is wrong at 1,785, the fix at none.

What changes for users: right values with `success = true`, and less time: sqrt(x) 4.5 instead of 41 microseconds, e^x 0.37 instead of 0.50.

## Notes

- Root cause in `src/quad_vec.rs`: the subintervals wait in a `BinaryHeap`, which hands out its largest element first, but `Ord for Subinterval` (lines 130 to 138, "we want a max heap, so reverse the ordering") puts the
  smallest error last in the order, that is, first out. So each step halves the interval that needs it least, and the bad one is never touched. **Confirmed** in a scratch copy: with the order the other way round 2 of the 46 points still fail, with 200 intervals as with 1,000 (x^-0.75 and x^-0.9, by 1.0e-9 and 2.4e-9 with 1,000).
- Checklist step 2 (part 104): the closed forms `_mp_antiderivative` and `_mp_mixed_antiderivative` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against their derivatives, numerical integration at 30 digits
  (one variable), a graded Gauss-Legendre sum in double precision (one and two variables) and known integrals.
- On `quad` 46 of 97 points fail with 200 intervals (as in the check) and with 1,000, each with `success = false`; list `QUAD_VEC` in `crates/check-scirs2-integrate/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, requested accuracy 1e-10, wrong means off by more than 1e-9 relatively): 1,000 intervals. Seed 10401, x^p on [0, 1], p in (-0.95, 3): 179 of 300 wrong. Seed 10402, peaks of width 1 to 1e-4: 215 of 300, by up to a factor of 47. Seed 10403, |x - c|: all 300, by up to 7.6e-4. Seed 10405, 1 + cos(p x), p in (0.5, 300): 227 of 300, by up to 25%.
  Seed 10407, bell curves of width 0.02 to 1: 87 of 300. Seed 10408, 1 / (1 + x^2) on long ranges: 257 of 300. In all but 4 of these runs `success` is false (the 4 are kinks and steps that no sample of the first rule tells from a smooth function).
- Gap-map row `scipy.integrate.quad`, where quadrature is the match (finding 090). Nothing was sent to the crate's authors.
