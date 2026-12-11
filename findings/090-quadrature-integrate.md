# 090: quadrature integrate (double exponential) is wrong by up to 17% on peaked integrands and its error estimate does not bound the error

- **Crate / version:** quadrature 0.1.2 (`quadrature::integrate(f, a, b, tol)`, used as a
  stand-in for SciPy's `quad`)
- **Severity:** high (silently wrong: 364.80 instead of 312.16 with tol = 1e-12, and the
  returned error estimate is often smaller than the true error)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** integrands with an endpoint singularity x^-p (p above about 0.57) or a
  sharp interior peak 1/(eps + x^2) (eps below about 2e-3), and long ranges; smooth
  integrands on short ranges are fine.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add quadrature@=0.1.2
fn main() {
    let cases: [(&str, fn(f64) -> f64, f64, f64, f64); 3] = [
        ("x^-0.5 on [0,1]", |x| x.powf(-0.5), 0.0, 1.0, 2.0),
        ("1/(1e-4+x^2) on [-1,1]", |x| 1.0 / (1e-4 + x * x), -1.0, 1.0, 200.0 * 100f64.atan()),
        ("1/(1+x^2) on [0,1000]", |x| 1.0 / (1.0 + x * x), 0.0, 1000.0, 1000f64.atan()),
    ];
    for (name, f, a, b, exact) in cases {
        let o = quadrature::integrate(f, a, b, 1e-12);
        println!("{name}: {:?} (estimate {:e}, true error {:e})",
                 o.integral, o.error_estimate, (o.integral - exact).abs());
    }
}
```

## Expected

| Integral (tol 1e-12) | Crate | Error estimate | True value (mpmath) | SciPy `quad` |
|---|---|---|---|---|
| x^-0.5 on [0, 1] | 1.9999997416581117 | 3.2e-8 (true error 2.6e-7) | 2 | error below 1e-13 |
| 1/(1e-4 + x^2) on [-1, 1] | 364.8046471052675 | 189 | 312.15933202164626 | error below 1e-13 |
| 1/(1 + x^2) on [0, 1000] | error 1.66e-11 | 4.07e-12 | atan(1000) | error below 1e-13 |

mpmath: closed forms (2, 200 atan(100), atan(1000)) and `mpmath.quad` agree at 50 and 100
digits.

## Notes

- Root cause: `src/double_exponential/constants.rs:6` truncates the tanh-sinh range at
  t in [-3, 3] (outer node 1 - 4.3e-14, so the part of x^-p nearest 0 is never sampled);
  `src/double_exponential/mod.rs:56` caps refinement at 7 levels (385 evaluations);
  `:86-93` estimates the error as the change between the last two levels, which is not a
  bound; `:40` silently replaces non-finite values with 0.
- In the 14 fixed cases the estimate fails to bound the true error in 6 (SciPy: 0 of 14;
  SciPy's worst error 6.3e-14).
- Off-grid (scratch scan, `default_rng(63)`, 100 points per family): x^-p, p U(0.05, 0.95):
  37 errors above 1e-6 (p from 0.572 to 0.943), estimate below the true error in 88, worst
  0.164 at p = 0.943. 1/(eps + x^2), eps = 10^U(-8, -1): 78 errors above 1e-6 (eps up to
  1.8e-3), worst 74.8 relative at eps = 1.06e-8.
- Gap-map row `scipy.integrate.quad`.
