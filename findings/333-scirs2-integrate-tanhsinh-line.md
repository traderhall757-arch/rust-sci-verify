# 333: scirs2-integrate tanhsinh is wrong for integrals from infinity down, for some functions on the whole line, and for logarithms there

- **Crate / version:** scirs2-integrate 0.6.6 (`tanhsinh::tanhsinh(f, a, b, options)`)
- **Severity:** high (silently wrong: 1.77 instead of 2.66, and pi instead of -pi/2, both with `success = true`)
- **Status:** approved (Claude, checklist complete, 2026-12-28)
- **Affected inputs:** (1) A range whose first limit is infinity or whose second is minus infinity: the integral of the whole line is given, with a plus sign, whatever the other limit is.
  (2) On the whole line, a function that is within 1e-10 of e^(-x^2) at -2, -1, 0, 1 and 2: its integral is given as sqrt(pi). (3) `log: true` on the whole line: every result. (4) A limit that is NaN: the integral is given as 0 with `success = true`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6
use scirs2_integrate::tanhsinh::{TanhSinhOptions, tanhsinh};
use std::f64::consts::PI;

fn main() {
    let (low, high) = (f64::NEG_INFINITY, f64::INFINITY);
    let show = |name: &str, r: scirs2_integrate::tanhsinh::TanhSinhResult<f64>| {
        println!("{name}: {:?} error {:.1e} success {}", r.integral, r.error, r.success);
    };
    // At every whole number this is e^(-x^2).
    let ripple = |x: f64| (-x * x).exp() * (1.0 + (PI * x).sin().powi(2));
    show("bell curve with a ripple", tanhsinh(ripple, low, high, None).unwrap());
    show("e^-x from inf to 0", tanhsinh(|x: f64| (-x).exp(), high, 0.0, None).unwrap());
    show("1/(1+x^2) from inf to 0", tanhsinh(|x: f64| 1.0 / (1.0 + x * x), high, 0.0, None).unwrap());
    show("1/(1+x^2) from inf to -inf", tanhsinh(|x: f64| 1.0 / (1.0 + x * x), high, low, None).unwrap());
    let log = || Some(TanhSinhOptions { log: true, ..Default::default() });
    show("ln of the integral of e^(-x^2)", tanhsinh(|x: f64| -x * x, low, high, log()).unwrap());
    show("ln of the integral of 1/(1+x^2)", tanhsinh(|x: f64| -(x * x).ln_1p(), low, high, log()).unwrap());
    show("from 0 to NaN", tanhsinh(|x: f64| x, 0.0, f64::NAN, None).unwrap());
}
```

Output:

```text
bell curve with a ripple: 1.7724538509055159 error 1.0e-15 success true
e^-x from inf to 0: inf error NaN success false
1/(1+x^2) from inf to 0: 3.141592653221066 error 7.1e-10 success true
1/(1+x^2) from inf to -inf: 3.141592653221066 error 1.8e-10 success true
ln of the integral of e^(-x^2): -8.444467676959279e28 error 7.4e26 success false
ln of the integral of 1/(1+x^2): -428651013699.9155 error 1.3e9 success false
from 0 to NaN: 0.0 error 0.0e0 success true
```

## Expected

| Integral | Crate | mpmath (true value) | SciPy `quad`, `tanhsinh` |
|---|---|---|---|
| e^(-x^2) (1 + sin^2(pi x)), whole line | 1.7724538509055159 | 2.65863493787799 | 2.65863493787799 |
| e^-x from inf to 0 | inf | -1 | -1 |
| 1 / (1 + x^2) from inf to 0 | 3.141592653221066 | -1.5707963267948966 | -1.5707963267948966 |
| ln of the integral of e^(-x^2), whole line | -8.4e28 (`success = false`) | 0.5723649429247001 | 0.5723649429247 |

## Fix

Part 131 (2026-12-28), in [the scirs2-integrate patch](../fixes/scirs2-integrate/0001-Fix-quad-quad_vec-tanhsinh-cubature-nquad-trapezoid-.patch), held, not submitted (rule 8). A range that runs down is integrated the other way round and gets the other sign; for a logarithm it is an error, because a negative integral has none. The special case for e^(-x^2) is gone. The whole line has its own change of variable, `x = sinh(pi sinh t) / 2`, for logarithms too.
A NaN limit, or twice the same infinity, is an error.
All 36 points of `quad_line` and 25 of `quad_log` pass (worst error 2.5e-15).

Off the grid (the scan under Notes): none of the 2,000 integrals is wrong (worst error 3.8e-15).

## Notes

- Root causes in `src/tanhsinh.rs`: (1) `determine_transform` knows (a, inf) and (-inf, b) only and sends every other pair with an infinite limit to the whole line. (2) `infinite_range_integral` returns sqrt(pi) once five samples agree with e^(-x^2).
  (3) The same function adds up f as it is and never looks at `options.log`. (4) Line 225 answers a limit that is NaN like an empty range. **Confirmed**: (1) and (2) in the reproduction, where the value for the whole line comes back for each reversed range and `sqrt(pi)` for the ripple after 5 evaluations; for (3) the patched copy, which differs by handling `log` on every range, is right at all 11 points.
- Checklist step 2: the closed form (DLMF 7.7.3 for the ripple; the logarithms of `_mp_antiderivative`) at 50 and 100 digits, and numerical integration with mpmath at 30 digits, both in `reference/tests/test_functions.py`.
- On `quad_line` 21 of 36 points fail and on `quad_log` 11 of 25, 8 of them here and 3 under finding 227; lists `TANHSINH_LINE`, `TANHSINH_LOG_LINE` and `TANHSINH_LOG_ENDS` in `crates/check-scirs2-integrate/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; `ChaCha8Rng` seed 13104, 400 integrals of each kind, accuracy 1e-10, wrong means off by more than 1e-9): e^(-x^2) (1 + p sin^2(q x)) on the whole line, q = pi to 4 pi: 400 wrong, all with `success = true`, by up to 78%; q up to 12 at random: none;
  s / (s^2 + x^2) from infinity to a >= 0: 400 wrong, all with `success = true`; the logarithm of a bell curve's integral on the whole line: 400 wrong, none with `success = true`; the logarithm of the integral of e^(-m x) on [0, 1]: 194 wrong, 116 with `success = true` (finding 227).
- Found in part 131, while finding 227 was fixed.
