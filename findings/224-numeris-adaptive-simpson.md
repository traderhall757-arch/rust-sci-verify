# 224: numeris adaptive_simpson takes a periodic function for a constant, and gives an error at singular ends and jumps

- **Crate / version:** numeris 0.7.1 (`quad::adaptive_simpson(f, a, b, tol)`, feature `quad`)
- **Severity:** high (silently wrong: 8e-32 instead of 0.5 for sin^2(4 pi x) on [0, 1]); medium for the errors
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) A function whose period fits into the range 4, 8, 12, ... times (any multiple of 4), such as sin^2(4 pi x) on [0, 1]: `Ok` with a
  value that ignores the wave. (2) `Err(MaxDepthExceeded)` where f is infinite at an end (x^-0.5, ln x at 0), rises there steeply (x^p with p below about 0.47, sqrt(1 - x^2) on [-1, 1])
  or jumps anywhere. Smooth functions, narrow peaks and kinks are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add numeris@=0.7.1 --features quad
use numeris::quad::adaptive_simpson;
use std::f64::consts::PI;

fn main() {
    for n in 1..=8 {
        // sin^2 over n whole periods of its square: the integral is 1/2 for every n.
        let f = |x: f64| (f64::from(n) * PI * x).sin().powi(2);
        println!("sin^2({n} pi x) on [0, 1]: {:?}", adaptive_simpson(f, 0.0, 1.0, 1e-10));
    }
    println!("1/sqrt(x) on [0, 1]: {:?}", adaptive_simpson(|x: f64| x.powf(-0.5), 0.0, 1.0, 1e-10));
    println!("x^0.25 on [0, 1]: {:?}", adaptive_simpson(|x: f64| x.powf(0.25), 0.0, 1.0, 1e-10));
    println!("step at 0.3: {:?}", adaptive_simpson(|x: f64| if x < 0.3 { 0.0 } else { 1.0 }, 0.0, 1.0, 1e-10));
}
```

Output:

```text
sin^2(1 pi x) on [0, 1]: Ok(0.5)
sin^2(2 pi x) on [0, 1]: Ok(0.5)
sin^2(3 pi x) on [0, 1]: Ok(0.5000000000000001)
sin^2(4 pi x) on [0, 1]: Ok(7.99871884086324e-32)
sin^2(5 pi x) on [0, 1]: Ok(0.5000000000000001)
sin^2(6 pi x) on [0, 1]: Ok(0.5000000000000001)
sin^2(7 pi x) on [0, 1]: Ok(0.49999999999999967)
sin^2(8 pi x) on [0, 1]: Ok(3.199487536345296e-31)
1/sqrt(x) on [0, 1]: Err(MaxDepthExceeded)
x^0.25 on [0, 1]: Err(MaxDepthExceeded)
step at 0.3: Err(MaxDepthExceeded)
```

## Expected

| Integral on [0, 1], tol 1e-10 | Crate | mpmath (true value) | SciPy `quad`, same accuracy |
|---|---|---|---|
| sin^2(4 pi x) | 7.99871884086324e-32 | 0.5 | 0.5 |
| x^-0.5 | error | 2 | 1.9999999999999991 |
| x^0.25 | error | 0.8 | 0.8000000000000004 |
| 0 below 0.3, 1 from there | error | 0.7 | 0.7000000000000001 |

## Notes

- Root causes in `src/quad/mod.rs`: (1) the first decision rests on f at five equally spaced places (the ends, the middle and the two quarter points). Where f repeats 4, 8, ... times they
  all have the same value, both Simpson sums agree (line 574) and the function returns. Gauss-Kronrod nodes (SciPy, quad-rs) are not equally spaced and see the wave. (2) Every halving also halves the piece's tolerance (line 582), so at
  a jump the error shrinks no faster than the tolerance and the limit of 50 halvings (`MAX_DEPTH`, line 456) ends the call; f is evaluated at the ends too, where it may be infinite.
- Checklist step 2 (part 104): the closed forms `_mp_antiderivative` and `_mp_mixed_antiderivative` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against their derivatives, numerical integration at 30 digits
  (one variable), a graded Gauss-Legendre sum in double precision (one and two variables) and known integrals.
- On `quad` 16 of 97 points fail: 5 waves with 4, 8, 16, 20 and 32 whole periods (2 instead of 1; list `QUAD_PERIODS` in `crates/check-numeris/src/expected.rs`) and 11 errors (`QUAD_ERROR`). No other value is off by more than 1e-9.
- Off-grid (scratch scans, not committed, rule 6; `numpy.random.default_rng`, requested accuracy 1e-10, wrong means off by more than 1e-9 relatively): 1 + cos(2 pi n x) on [0, 1] for n = 1 to 100: wrong for the 25 multiples of 4. Seed 10405, 1 + cos(p x), p in (0.5, 300): 2 of 300 wrong, both within 0.3 of a multiple of 8 pi. Seed 10401, x^p, p in (-0.95, 3): an error for
  the 106 with p up to 0.472, none wrong. Seed 10402, peaks of width 1 to 1e-4: none. Seed 10403, |x - c|: none. Seed 10404, steps: an error for all 300. Seed 10407, bell curves of width 0.02 to 1: 1 of 300 wrong (width 0.023, which no sample met). Seed 10408, 1 / (1 + x^2) on long ranges: none.
- There is no limit on the number of pieces, only on their depth, so a function that oscillates without end at a place in the range can keep the call busy: 1 + cos(10 / x) from 1 to 0 had not returned after a million evaluations. The check ends such calls there (no point of `quad` comes near it).
- **Work-around:** split the range once at an uneven place, for example at a + 0.37 (b - a), and add the two parts.
- Gap-map row `scipy.integrate.quad`, where quadrature is the match (finding 090). No patch is written here; nothing was sent to the crate's authors.
