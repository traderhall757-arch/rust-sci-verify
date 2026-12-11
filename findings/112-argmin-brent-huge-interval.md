# 112: argmin BrentOpt turns NaN on intervals wider than about 1.3e154

- **Crate / version:** argmin 0.11.0 (`solver::brent::BrentOpt`)
- **Severity:** medium (a wrong minimizer, returned with status MaxItersReached rather than convergence; relative error 0.48)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** brackets where |x - v| exceeds about 1.34e154 during the search: in the scan below, s >= 3.53e154 fails and s <= 2.70e153 passes for f = (x/s - 3)^2 on [s, 10 s].

## Reproduction

```rust
// cargo new repro && cd repro && cargo add argmin@=0.11.0
// argmin 0.11.0 BrentOpt on f(x) = (x/1e200 - 3)^2 over [1e200, 1e201]; true minimizer x* = 3e200.
use argmin::core::{CostFunction, Error, Executor, State};
use argmin::solver::brent::BrentOpt;
struct F(f64);
impl CostFunction for F {
    type Param = f64;
    type Output = f64;
    fn cost(&self, x: &f64) -> Result<f64, Error> {
        Ok((x / self.0 - 3.0).powi(2))
    }
}
fn main() {
    for s in [1e150, 1e160, 1e200] {
        let solver = BrentOpt::new(s, 10.0 * s).set_tolerance(f64::EPSILON.sqrt(), 1e-11 * s);
        let res = Executor::new(F(s), solver).configure(|st| st.max_iters(1000)).run().unwrap();
        let st = res.state();
        let x = st.get_best_param().unwrap();
        println!("s = {s:e}: x = {x:e}  x/s = {:.17}  status {:?}  iters {}", x / s, st.get_termination_status(), st.get_iter());
    }
}
```

Output:

```text
s = 1e150: x = 3.0000000000000012e150  x/s = 3.00000000000000133  status Terminated(SolverConverged)  iters 6
s = 1e160: x = 4.437694101250946e160  x/s = 4.43769410125094588  status Terminated(MaxItersReached)  iters 1000
s = 1e200: x = 4.437694101250946e200  x/s = 4.43769410125094588  status Terminated(MaxItersReached)  iters 1000
```

## Expected

| Input (f = (x/s - 3)^2 on [s, 10 s]) | Crate | mpmath (true value) | SciPy `brent`, bracket (s, 3.7 s, 10 s) |
|---|---|---|---|
| s = 1e160 | 4.437694101250946e160 | 3e160 | x/s = 3.0 |
| s = 1e200 | 4.437694101250946e200 | 2.9999999999999999e200 (3 x double(1e200)) | x/s = 2.99999999378 |

The minimizer is analytic; mpmath at 50 and 100 digits rounds to the same doubles. The
crate returns its first golden-section point.

## Notes

- Root cause (`src/solver/brent/brentopt.rs`): line 144 computes
  `(self.x - self.v) * (self.x - self.v) * (self.fx - self.fw) - ...`, squaring the
  difference of two points first; that overflows, and inf - inf = NaN for p and q (line 146).
  Every comparison with NaN in the step choice is false, so d and u are NaN (169-174); fu =
  NaN fails `fu <= self.fx`, so line 195 stores `self.b = self.u` = NaN and the stop test
  (133 on) can never succeed. SciPy computes (x - v)((x - v)(fx - fw)) and survives.
- Off-grid (part 63c scratch scan): s = 10^u, u uniform in (-300, 300) from splitmix64
  seeded 63, 2000 draws: 479 with error above 1e-6, exactly the draws with s >= 3.53e154.
- Separately, the default tolerance (1e-5) is a known convention (part 63 batch 1); this check
  set it to sqrt(eps) relative and 1e-11 s absolute.
- Gap-map row `scipy.optimize.brent` (`docs/gap-map/spot-checks.csv`).
