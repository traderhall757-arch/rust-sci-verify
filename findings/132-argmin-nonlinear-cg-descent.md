# 132: argmin NonlinearConjugateGradient fails with an error instead of returning the minimizer

- **Crate / version:** argmin 0.11.0 (`solver::conjugategradient::NonlinearConjugateGradient` with `MoreThuenteLineSearch`)
- **Severity:** high (no result at all on Rosenbrock from the standard start; 449 of 500 random Rosenbrock starts fail before reaching the minimum)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** most problems: the Polak-Ribiere (and PR+) direction is often not a descent direction after an inexact line search, and there is no fallback; problems that converge exactly fail on the next iteration because the solver has no gradient-norm stop.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add argmin@=0.11.0 && cargo add argmin-math@=0.5.1 --features vec
// argmin 0.11.0 NonlinearConjugateGradient + MoreThuenteLineSearch (defaults) on two problems with known minimizers.
use argmin::core::{CostFunction, Error, Executor, Gradient};
use argmin::solver::conjugategradient::beta::{PolakRibiere, PolakRibierePlus};
use argmin::solver::conjugategradient::NonlinearConjugateGradient;
use argmin::solver::linesearch::MoreThuenteLineSearch;

struct Booth; // (x + 2y - 7)^2 + (2x + y - 5)^2, minimizer (1, 3)
impl CostFunction for Booth {
    type Param = Vec<f64>;
    type Output = f64;
    fn cost(&self, x: &Vec<f64>) -> Result<f64, Error> {
        Ok((x[0] + 2.0 * x[1] - 7.0).powi(2) + (2.0 * x[0] + x[1] - 5.0).powi(2))
    }
}
impl Gradient for Booth {
    type Param = Vec<f64>;
    type Gradient = Vec<f64>;
    fn gradient(&self, x: &Vec<f64>) -> Result<Vec<f64>, Error> {
        let (r1, r2) = (x[0] + 2.0 * x[1] - 7.0, 2.0 * x[0] + x[1] - 5.0);
        Ok(vec![2.0 * r1 + 4.0 * r2, 4.0 * r1 + 2.0 * r2])
    }
}
struct Rosen; // 100 (y - x^2)^2 + (1 - x)^2, minimizer (1, 1)
impl CostFunction for Rosen {
    type Param = Vec<f64>;
    type Output = f64;
    fn cost(&self, x: &Vec<f64>) -> Result<f64, Error> {
        Ok(100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2))
    }
}
impl Gradient for Rosen {
    type Param = Vec<f64>;
    type Gradient = Vec<f64>;
    fn gradient(&self, x: &Vec<f64>) -> Result<Vec<f64>, Error> {
        Ok(vec![-400.0 * x[0] * (x[1] - x[0] * x[0]) - 2.0 * (1.0 - x[0]), 200.0 * (x[1] - x[0] * x[0])])
    }
}
fn main() {
    for k in [2u64, 3, 100] {
        let s = NonlinearConjugateGradient::new(MoreThuenteLineSearch::new(), PolakRibiere::new());
        match Executor::new(Booth, s).configure(|st| st.param(vec![0.0, 0.0]).max_iters(k)).run() {
            Ok(r) => println!("Booth max_iters {k}: x = {:?}", r.state.best_param.unwrap()),
            Err(e) => println!("Booth max_iters {k}: Err({e})"),
        }
    }
    let s = NonlinearConjugateGradient::new(MoreThuenteLineSearch::new(), PolakRibierePlus::new());
    match Executor::new(Rosen, s).configure(|st| st.param(vec![-1.2, 1.0]).max_iters(1000)).run() {
        Ok(r) => println!("Rosenbrock PR+: x = {:?}", r.state.best_param.unwrap()),
        Err(e) => println!("Rosenbrock PR+: Err({e})"),
    }
}
```

Output:

```text
Booth max_iters 2: x = [0.9999999999999983, 2.9999999999999982]
Booth max_iters 3: x = [1.0, 3.0]
Booth max_iters 100: Err(Condition violated: "`MoreThuenteLineSearch`: Search direction must be a descent direction.")
Rosenbrock PR+: Err(Condition violated: "`MoreThuenteLineSearch`: Search direction must be a descent direction.")
```

## Expected

The minimizers are (1, 3) for Booth and (1, 1) for Rosenbrock (exact). SciPy 1.18.1 `fmin_cg`
(gtol 1e-8) returns [1.0000000000000022, 3.0000000000000018] and [1.000000000055709,
1.0000000001116387]. In the crate the minimizer for Booth is reached after 3 iterations, and
the next iteration turns the run into an error.

## Notes

- Root cause: `src/solver/conjugategradient/nonlinear_cg.rs:210-217` forms p = -g + beta p
  without checking g . p < 0; a restart happens only on the iteration count or the optional
  orthogonality test. `src/solver/linesearch/morethuente.rs:351-356` then returns
  `ConditionViolated` as an error, which `Executor::run` propagates, so the caller gets neither
  the best point so far nor a status. For Rosenbrock the first More-Thuente step from
  (-1.2, 1) to (-1.0143017958430904, 1.075795185370167) satisfies the strong Wolfe conditions,
  yet the Polak-Ribiere direction there has p . g = +14.47 (beta 0.0808). After exact
  convergence g = 0 and p = 0, so the same check fires on the next iteration. SciPy's
  `_minimize_cg` adds a sufficient-descent condition to its line search and falls back.
- Off-grid (part 63d scratch scans, splitmix64 seed 63): 500 random SPD quadratics
  (n = 2..6, PR, 200 iterations): 369 errors. 500 Rosenbrock starts in [-2, 2]^2 (2,000
  iterations): PR 449 errors before reaching the minimum and 45 after; PR+ 375 and 43. SciPy
  solves all 500 starts within the allowance.
- This is a different code path from finding 113 (Hager-Zhang line search with L-BFGS).
- Gap-map row `scipy.optimize.fmin_cg` (`docs/gap-map/spot-checks.csv`).
