# 109: scirs2-integrate nquad is a fixed 7-point rule per axis that always reports convergence

- **Crate / version:** scirs2-integrate 0.6.6 (`cubature::nquad`, `CubatureOptions`)
- **Severity:** high (silently wrong: errors from 2e-2 up to a factor of 13, always with `converged = true`)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every integrand that a 7 x 7 Gauss-Legendre tensor rule does not resolve: oscillatory (cos(w(x + y)) on [0, 1]^2 from w about 5.3 up), peaked and endpoint-singular integrands. Low-degree polynomials and smooth slowly varying integrands are right. The returned `abs_error` is about eps |I| and never bounded the true error (0 of 24 cases).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6
use scirs2_integrate::cubature::{nquad, CubatureOptions};

fn main() {
    let opts = || Some(CubatureOptions { abs_tol: 1e-10, rel_tol: 1e-10, ..Default::default() });
    // exact: Re[((e^{20i}-1)/(20i)) ((e^{10i}-1)/(10i))] = -0.0079262045857532226
    let r = nquad(|a: &[f64]| (20.0 * a[0] + 10.0 * a[1]).cos(), &[(0.0, 1.0), (0.0, 1.0)], opts()).unwrap();
    println!("cos(20x+10y): value={:?} abs_error={:?} converged={} n_evals={}", r.value, r.abs_error, r.converged, r.n_evals);
    // exact: 4
    let r = nquad(|a: &[f64]| 1.0 / (a[0] * a[1]).sqrt(), &[(0.0, 1.0), (0.0, 1.0)], opts()).unwrap();
    println!("1/sqrt(xy):   value={:?} abs_error={:?} converged={} n_evals={}", r.value, r.abs_error, r.converged, r.n_evals);
    // exact: (pi/100) erf(5)^2 = 0.031415926535801331
    let r = nquad(|a: &[f64]| (-100.0 * ((a[0] - 0.5).powi(2) + (a[1] - 0.5).powi(2))).exp(), &[(0.0, 1.0), (0.0, 1.0)], opts()).unwrap();
    println!("gauss peak:   value={:?} abs_error={:?} converged={} n_evals={}", r.value, r.abs_error, r.converged, r.n_evals);
}
```

Output:

```text
cos(20x+10y): value=-0.004908914648181927 abs_error=1.4120247566186976e-16 converged=true n_evals=49
1/sqrt(xy):   value=3.5489723588978976 abs_error=7.880301653213401e-16 converged=true n_evals=49
gauss peak:   value=0.04630951739793211 abs_error=1.02827784948927e-17 converged=true n_evals=49
```

## Expected

| Integral on [0, 1]^2, tolerances 1e-10 | Crate | mpmath (true value) | SciPy `dblquad`, same tolerances |
|---|---|---|---|
| cos(20x + 10y) | -0.004908914648181927 | -0.0079262045857532226 | relative error 1.5e-15 |
| 1 / sqrt(xy) | 3.5489723588978976 | 4 | relative error 4.4e-16 |
| exp(-100 ((x - 1/2)^2 + (y - 1/2)^2)) | 0.04630951739793211 | 0.031415926535801331 | relative error 0 |

True values from closed forms (Re[((e^20i - 1)/20i) ((e^10i - 1)/10i)], 4,
(pi/100) erf(5)^2) at 50 and 100 digits; `mpmath.quad` at 50 digits, split at the peak,
agrees to 1.3e-28.

## Notes

- Root cause (`src/cubature.rs`): the rule commented as "7-point Gauss-Kronrod" (line 345)
  is the 7-point Gauss-Legendre rule (346-365), applied once per dimension (loop at 378) with
  no subdivision; the leaf "error" is |f| eps (292), summed with the weights (406), so it
  never measures quadrature error and `converged` is always true (421). The fields
  `max_evals` and `max_recursion_depth` (27, 29) are never read, and `gauss_rule_result`
  (375, 402) is computed but unused.
- Off-grid (part 63c scratch scans): cos(w(x + y)) on [0, 1]^2, w uniform in (0.5, 40),
  numpy `default_rng(63)`, 200 draws, tolerances 1e-10: 174 beyond the allowance, 145 with
  absolute error above 1e-6 (worst 0.448), all with `converged = true`; failures start at
  w about 5.3. 1/(s^2 + (x - 1/2)^2 + (y - 1/2)^2), s = 10^U(-2, 0), `default_rng(64)`,
  40 draws: 40 beyond, 35 with relative error above 1e-6 (worst 13).
- The function integrates over rectangles only (SciPy's `dblquad` takes curved limits).
- Gap-map row `scipy.integrate.dblquad` (`docs/gap-map/spot-checks.csv`).
