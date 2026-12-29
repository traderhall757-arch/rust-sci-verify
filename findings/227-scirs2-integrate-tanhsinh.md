# 227: scirs2-integrate tanhsinh leaves out both ends of the range, so it stops near 1e-9 whatever accuracy is asked for

- **Crate / version:** scirs2-integrate 0.6.6 (`tanhsinh::tanhsinh(f, a, b, options)`)
- **Severity:** high (silently wrong: errors of 5e-9 with `success = true` at a requested 1e-10, and 1.3e-5 at a requested 1e-6)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Functions with much of their integral next to an end: x^p with p below about -0.1 and ln x at 0, e^-x on [0, 100], x^-2 on [1, 100], slow tails on infinite ranges.
  The error is about 5e-11 (b - a) times f near the end, for x^-0.5 7e-6 and for x^-0.9 9%. (2) Narrow peaks, kinks and jumps inside the range, by up to a factor of 500, mostly with `success = false`. Smooth functions on short ranges are right to about 1e-10, not better.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6
use scirs2_integrate::tanhsinh::{TanhSinhOptions, tanhsinh};

fn main() {
    // The last column is the true value.
    let cases: [(&str, fn(f64) -> f64, f64, f64, f64); 6] = [
        ("ln x on [0, 1]", |x| x.ln(), 0.0, 1.0, -1.0),
        ("e^-x on [0, 100]", |x| (-x).exp(), 0.0, 100.0, 1.0),
        ("x^-2 on [1, 100]", |x| x.powi(-2), 1.0, 100.0, 0.99),
        ("x^-0.5 on [0, 1]", |x| x.powf(-0.5), 0.0, 1.0, 2.0),
        ("e^(-0.01 x) on [0, inf)", |x| (-0.01 * x).exp(), 0.0, f64::INFINITY, 100.0),
        ("|x - 0.3| on [0, 1]", |x| (x - 0.3).abs(), 0.0, 1.0, 0.29),
    ];
    for (name, f, a, b, exact) in cases {
        for tol in [1e-6, 1e-10, 1e-13] {
            let r = tanhsinh(f, a, b, Some(TanhSinhOptions { atol: tol, rtol: tol, ..Default::default() })).unwrap();
            println!("{name}, tol {tol:e}: {:?} error {:.1e} success {} true error {:.1e}", r.integral, r.error, r.success, (r.integral - exact).abs());
        }
    }
}
```

Output (the lines at 1e-6 and 1e-10):

```text
ln x on [0, 1], tol 1e-6: -0.9999999981327105 error 1.7e-9 success true true error 1.9e-9
ln x on [0, 1], tol 1e-10: -0.9999999988104769 error 5.3e-11 success true true error 1.2e-9
e^-x on [0, 100], tol 1e-6: 0.9999999953909183 error 6.1e-9 success true true error 4.6e-9
e^-x on [0, 100], tol 1e-10: 0.9999999950224834 error 5.8e-11 success true true error 5.0e-9
x^-2 on [1, 100], tol 1e-6: 0.9899999954365527 error 3.1e-9 success true true error 4.6e-9
x^-2 on [1, 100], tol 1e-10: 0.9899999950717633 error 5.8e-11 success true true error 4.9e-9
x^-0.5 on [0, 1], tol 1e-6: 1.999987095091383 error 1.2e-6 success true true error 1.3e-5
x^-0.5 on [0, 1], tol 1e-10: 1.999985889567658 error 8.2e-8 success false true error 1.4e-5
e^(-0.01 x) on [0, inf), tol 1e-6: 99.99999999996625 error 1.4e-6 success true true error 3.4e-11
e^(-0.01 x) on [0, inf), tol 1e-10: 99.99999999995846 error 7.8e-12 success true true error 4.2e-11
|x - 0.3| on [0, 1], tol 1e-6: 0.29000014635252086 error 6.1e-8 success true true error 1.5e-7
|x - 0.3| on [0, 1], tol 1e-10: 0.2899999535577623 error 1.9e-7 success false true error 4.6e-8
```

## Expected

| Integral, accuracy 1e-10 | Crate | mpmath (true value) | SciPy `quad`, same accuracy |
|---|---|---|---|
| e^-x on [0, 100] | 0.9999999950224834 | 1 | 1.0000000000000002 |
| x^-2 on [1, 100] | 0.9899999950717633 | 0.99 | 0.99 |
| ln x on [0, 1] | -0.9999999988104769 | -1 | -0.9999999999999999 |
| x^-0.5 on [0, 1] | 1.999985889567658 | 2 | 1.9999999999999991 |

## Fix

Part 131 (2026-12-28), in [the scirs2-integrate patch](../fixes/scirs2-integrate/0001-Fix-quad-quad_vec-tanhsinh-cubature-nquad-trapezoid-.patch), held, not submitted (rule 8). The nodes reach 1e-304 of the length from each end, with the distance from the end formed by itself, and an estimate of what lies beyond them counts in the error. A half line and the whole line have changes of variable of their own (exp-sinh and sinh-sinh).
Where a finer step does not help, the range is split, so that a peak, a kink or a jump comes to lie at an end. The integrals' logarithms (`log: true`) take the same way on every range. See also finding [333](333-scirs2-integrate-tanhsinh-line.md).
All 97 points of `quad`, 24 of `quad_inf` and 25 of `quad_log` pass (worst error 7.1e-11 for a requested 1e-10; 2.8e-16 on `quad_inf`).

Off the grid (scratch scan, `random.Random` seeds 13101 to 13103, true values from the closed forms with mpmath, accuracy 1e-10): 3,150 integrals. The release is wrong at 1,169, 275 of them with `success = true`; the fix at 3: one of 300 kinks (2.8e-10 off) and two of 100 bell curves on the whole line, of widths 0.10 and 0.12, which lie between the first nodes and are given as 0, as in the release.

What changes for users: e^x on [0, 1] takes 8.4 instead of 6.1 microseconds, cos(20 x) 17 instead of 24, a bell curve on [0, inf) 31 instead of 24. A function with a jump takes up to 5,700 evaluations.
`nsum`, which calls `tanhsinh` for the tail of an infinite sum, gains: of 500 sums of k^-p, 39 were off by more than 1e-6 (up to 1.5%), now none is (worst 4.6e-9).

## Notes

- Root causes in `src/tanhsinh.rs`: (1) line 116 drops every node with 1 - |x| < 1e-10 or a weight below 1e-15, and line 86 stops at t = 3.5, so a strip of 5e-11 of the range at each end never counts; every level drops the same strip, so the change between levels, which is the reported error, does not see it.
  (2) The range is never split, so a peak or kink inside it is met only by finer sums over the whole range (10 levels). **Confirmed** in a scratch copy without the two limits of line 116: 16 instead of 25 points of `quad` fail, all but x^p of kind (2), and the reported error is below the true one at 4 instead of 67 of the 97 points.
- Checklist step 2 (part 104): the closed forms `_mp_antiderivative` and `_mp_mixed_antiderivative` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against their derivatives, numerical integration at 30 digits
  (one variable), a graded Gauss-Legendre sum in double precision (one and two variables) and known integrals.
- On `quad` 25 of 97 points fail and on `quad_inf` 1 of 24 (x^-1.5 on [1, inf)); lists `TANHSINH` and `TANHSINH_INF`, and with `log: true` on `quad_log` 3 of 25 (part 131, `TANHSINH_LOG_ENDS`), in `crates/check-scirs2-integrate/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, requested accuracy 1e-10, wrong means off by more than 1e-9 relatively): seed 10408, 1 / (1 + x^2) on ranges up to 1e4 long: 135 of 300 wrong, 43 of them with `success = true`. Seed 10401, x^p on [0, 1], p in (-0.95, 3): 68 of 300, by up to 25%. Seed 10402, peaks: 101 of 300. Seed 10403, |x - c|: 287 of 300. Seeds 10405 and
  10407, waves and bell curves: none. Seed 10409, 400 integrals over infinite ranges: 40 wrong; the worst, a bell curve of width 0.11 at -2.7, is given as 1.5e-15 instead of 1.77 with `success = true`.
- It is still the only function of the crates checked here that handles infinite ranges: 23 of the 24 points of `quad_inf` are right.
- Gap-map row `scipy.integrate.quad`, where quadrature is the match (finding 090). Nothing was sent to the crate's authors.
