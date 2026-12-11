# 108: scirs2-integrate LSODA returns NaN with success = true, and a 4% error from its first step

- **Crate / version:** scirs2-integrate 0.6.6 (`ode::solve_ivp` with `ODEMethod::LSODA`)
- **Severity:** high (silently wrong: NaN or values off by several percent with `success = true`)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every problem checked: y' = -y on [0, 5] gives NaN with success = true at rtol 1e-6 and an error at rtol 1e-10; the first step is an unchecked Euler step of 5% of the span; stiff problems (Robertson, Van der Pol with mu = 1000, Prothero-Robinson) give an error or NaN; the last returned t can pass t_end.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-integrate@=0.6.6 scirs2-core@=0.6.6 (scirs2-core only for the ndarray types)
use scirs2_core::ndarray::{array, ArrayView1};
use scirs2_integrate::ode::{solve_ivp, ODEMethod, ODEOptions};

fn main() {
    // y' = -y, y(0) = 1 on [0, 5]; exact y(t) = exp(-t)
    for (rtol, atol) in [(1e-3, 1e-6), (1e-6, 1e-9), (1e-10, 1e-12)] {
        let opts = ODEOptions { method: ODEMethod::LSODA, rtol, atol, max_steps: 100_000, ..Default::default() };
        match solve_ivp(|_t: f64, y: ArrayView1<f64>| array![-y[0]], [0.0, 5.0], array![1.0], Some(opts)) {
            Ok(r) => println!(
                "rtol={rtol:e}: success={} steps={} y(t={:?})={:?} (exact {:?}); y(t={:?})={:?} (exact {:?})",
                r.success, r.t.len(), r.t[1], r.y[1][0], (-r.t[1]).exp(),
                r.t.last().unwrap(), r.y.last().unwrap()[0], (-5.0f64).exp()
            ),
            Err(e) => println!("rtol={rtol:e}: Err({e})"),
        }
    }
}
```

Output:

```text
rtol=1e-3: success=true steps=146 y(t=0.25)=0.75 (exact 0.7788007830714049); y(t=5.0)=0.006237972606278812 (exact 0.006737946999085467)
rtol=1e-6: success=true steps=11 y(t=0.25)=0.75 (exact 0.7788007830714049); y(t=5.0)=NaN (exact 0.006737946999085467)
rtol=1e-10: Err(Convergence error: Step size too small after method switch)
```

## Expected

| Input (y' = -y, y(0) = 1) | Crate | mpmath (true value) | SciPy `odeint`, same rtol and atol |
|---|---|---|---|
| y(0.25), rtol 1e-6 | 0.75 | 0.7788007830714049 | (no step at t = 0.25) |
| y(5), rtol 1e-6 | NaN (success = true) | 0.006737946999085467 | 2.25e-6 relative error |
| y(5), rtol 1e-10 | Err | 0.006737946999085467 | 6.3e-10 relative error |

The exact solution is e^-t. Second route for the other problems: Robertson by
`mpmath.odefun` at 50 and 60 digits; Van der Pol by SciPy's Radau and odeint at rtol 1e-13,
which agree to 3e-12; SciPy odeint is within the allowance (10 x (rtol |y| + atol)) on every
problem.

## Notes

- Root causes (`src/ode/methods/lsoda.rs`): the BDF predictor at lines 1070-1071 divides by
  `state.t - t_history[last]`, but `add_to_history` (line 335) has already pushed the
  current point, so the ratio is inf and (y - y_prev) x inf = NaN; the Newton and Adams error
  norms use `F::max`, which drops NaN (lines 1107 and 754), so NaN steps are accepted; the
  first step (679-699) is explicit Euler with no error estimate and h0 = 5% of the span
  (`src/ode/solver.rs:136`); the Adams predictor uses the current derivative twice (712);
  the last step is clipped to t_end and then raised again by `.max(min_step)` (313-318),
  with min_step defaulting to 0.01% of the span (`solver.rs:142`), which also causes the
  "Step size too small" errors.
- Off-grid (scratch scan, `default_rng(20261211)`): 40 draws of y' = -y on [0, T], T =
  10^U(-1, 1.5), rtol = 10^U(-9, -2), atol = 1e-3 rtol: 12 NaN with success = true, 1 error,
  16 beyond the allowance (worst finite relative error 7.1), 11 within. SciPy odeint is within
  the allowance on all 40.
- The crate returns its own steps rather than values at a requested t array; the check
  compared at the returned steps.
- Gap-map row `scipy.integrate.odeint` (wrong).
