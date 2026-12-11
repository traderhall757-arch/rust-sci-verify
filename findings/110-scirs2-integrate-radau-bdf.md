# 110: scirs2-integrate solve_ivp Radau and BDF are wrong with success = true

- **Crate / version:** scirs2-integrate 0.6.6 (`ode::solve_ivp` with `ODEMethod::Radau` and `ODEMethod::Bdf`; `solve_ivp_with_events`)
- **Severity:** high (silently wrong: 5% to 49% error on y' = -y, 2300% on the harmonic oscillator, with `success = true`)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every problem tried with Radau or BDF: y' = -y, the harmonic oscillator, a stiff linear system, Prothero-Robinson; at rtol 1e-10 with atol 1e-12 both return an error on every problem. RK45, RK23 and DOP853 are within the allowance. Event times from `solve_ivp_with_events` are off by 1.8e-3 (DOP853, rtol 1e-6) to 0.136 (BDF).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6 scirs2-core@=0.6.6 (scirs2-core only for the ndarray types)
use scirs2_core::ndarray::{array, ArrayView1};
use scirs2_integrate::ode::{solve_ivp, ODEMethod, ODEOptions};

fn main() {
    for method in [ODEMethod::Bdf, ODEMethod::Radau] {
        for (rtol, atol) in [(1e-6, 1e-9), (1e-10, 1e-12)] {
            let opts = ODEOptions { method, rtol, atol, max_steps: 1_000_000, ..Default::default() };
            // y' = -y, y(0) = 1 on [0, 5]; exact y(t) = exp(-t)
            match solve_ivp(|_t: f64, y: ArrayView1<f64>| array![-y[0]], [0.0, 5.0], array![1.0], Some(opts.clone())) {
                Ok(r) => println!("{method:?} rtol={rtol:e} decay: success={} y(5)={:?} exact={:?}", r.success, r.y.last().unwrap()[0], (-5.0f64).exp()),
                Err(e) => println!("{method:?} rtol={rtol:e} decay: Err({e})"),
            }
            // y'' = -y, y(0) = 1, y'(0) = 0 on [0, 10]; exact y(t) = cos t
            match solve_ivp(|_t: f64, y: ArrayView1<f64>| array![y[1], -y[0]], [0.0, 10.0], array![1.0, 0.0], Some(opts)) {
                Ok(r) => println!("{method:?} rtol={rtol:e} oscillator: success={} y(10)={:?} exact={:?}", r.success, r.y.last().unwrap()[0], 10.0f64.cos()),
                Err(e) => println!("{method:?} rtol={rtol:e} oscillator: Err({e})"),
            }
        }
    }
}
```

Output:

```text
Bdf rtol=1e-6 decay: success=true y(5)=0.006192050130393997 exact=0.006737946999085467
Bdf rtol=1e-6 oscillator: success=true y(10)=-0.2644798557593407 exact=-0.8390715290764524
Bdf rtol=1e-10 decay: Err(Convergence error: Newton iteration failed to converge with minimum step size)
Bdf rtol=1e-10 oscillator: Err(Convergence error: Newton iteration failed to converge with minimum step size)
Radau rtol=1e-6 decay: success=true y(5)=0.00710666576992567 exact=0.006737946999085467
Radau rtol=1e-6 oscillator: success=true y(10)=-0.8388641757195757 exact=-0.8390715290764524
Radau rtol=1e-10 decay: Err(Convergence error: Newton iteration failed to converge with minimum step size)
Radau rtol=1e-10 oscillator: Err(Convergence error: Newton iteration failed to converge with minimum step size)
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `solve_ivp`, same method and tolerances |
|---|---|---|---|
| y' = -y, y(5), BDF, rtol 1e-6 | 0.006192050130393997 | 0.006737946999085467 | relative error 1.1e-5 |
| oscillator y(10), BDF, rtol 1e-6 | -0.2644798557593407 | -0.8390715290764524 | relative error 1.6e-5 |
| y' = -y, y(5), Radau, rtol 1e-6 | 0.00710666576992567 | 0.006737946999085467 | relative error 7.1e-9 |
| y' = -y, y(5), Radau or BDF, rtol 1e-10 | Err | 0.006737946999085467 | 8.0e-14 (Radau), 6.9e-9 (BDF) |

The exact solutions are e^-t and cos t (mpmath at 50 and 100 digits); Robertson's problem by
`mpmath.odefun` at 50 and 60 digits.

## Notes

- Root causes (`src/ode/methods/implicit.rs`):
  - BDF: the order is fixed at 2 (line 47) with constant-step coefficients (138-179) while
    h changes every step (x 1.2 at 411); there is no local error estimate, and the step size
    follows the Newton iteration count only (405-416). Newton "convergence" needs the
    residual scaled by atol + rtol |y| to be at most 1e-8 (378-386), which atol = 1e-12 makes
    unreachable: hence the error.
  - Radau: the Butcher coefficients have 10 digits (513-529); Newton uses a per-component
    block-diagonal Jacobian that ignores coupling (comment 618-619, loop 623, update 754);
    the same 1e-8 residual test (554, 605-612), no error estimate, and step sizes from the
    Newton count (786-790).
  - The default first step is 1% of the span (`src/ode/solver.rs:112-115`).
  - Events: `solve_ivp_with_events` builds a cubic Hermite dense output from the accepted
    steps (`solver.rs:488-494`) instead of the method's own interpolant, and bisects with a
    fixed tolerance of 1e-10 (`src/ode/utils/events.rs:309`).
- Off-grid (part 63c scratch scan): y' = -lambda y, y(0) = 1 on [0, T], lambda uniform in
  (0.1, 10), T uniform in (0.5, 10), rtol = 10^U(-8, -4), atol = 1e-3 rtol, numpy
  `default_rng(63)`, 60 draws per method: BDF 5 errors and 55 of 55 others beyond the
  allowance 10 (rtol |y| + atol), all with `success = true`; Radau 60 of 60 beyond, all with
  `success = true`.
- LSODA from the same crate is finding 108.
- Gap-map row `scipy.integrate.solve_ivp` (`docs/gap-map/spot-checks.csv`).
