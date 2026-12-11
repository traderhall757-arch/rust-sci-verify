# 133: scirs2-optimize minimize_powell stops at the start of a line and reports success when phi(1) equals phi(0)

- **Crate / version:** scirs2-optimize 0.6.6 (`unconstrained::minimize_powell`)
- **Severity:** high (silently wrong minimizer with `success = true`; relative error 0.5 below)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** problems where the minimizer along a search direction lies exactly half the initial unit step away, so the function has the same value at steps 0 and 1 (621 of 621 grid problems with such a coordinate, 0 of 2,000 random ones). Also, the golden-section stop is absolute (1e-8 in the step), which limits accuracy for small minimizers.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-optimize@=0.6.6 scirs2-core@=0.6.6
// scirs2-optimize 0.6.6 minimize_powell: minimizer half a unit step from the start along a coordinate.
use scirs2_core::ndarray::{array, ArrayView1};
use scirs2_optimize::unconstrained::{minimize_powell, Bounds, Options};

fn main() {
    // unbounded: f = (x - 1)^2 + (y - 0.5)^2 from (0, 0); minimizer (1, 0.5)
    let f = |x: &ArrayView1<f64>| (x[0] - 1.0).powi(2) + (x[1] - 0.5).powi(2);
    let opts = Options { ftol: 1e-12, max_iter: 10000, ..Options::default() };
    let r = minimize_powell(f, array![0.0, 0.0], &opts).unwrap();
    println!("unbounded: x = {:?} success = {} f = {}", r.x.to_vec(), r.success, r.fun);
    // bounded [0,1]^2: f = (x - 2)^2 + (y - 0.5)^2 from (0, 0); minimizer (1, 0.5)
    let g = |x: &ArrayView1<f64>| (x[0] - 2.0).powi(2) + (x[1] - 0.5).powi(2);
    let opts = Options { ftol: 1e-12, max_iter: 10000, bounds: Some(Bounds::new(&[(Some(0.0), Some(1.0)), (Some(0.0), Some(1.0))])), ..Options::default() };
    let r = minimize_powell(g, array![0.0, 0.0], &opts).unwrap();
    println!("bounded:   x = {:?} success = {} f = {}", r.x.to_vec(), r.success, r.fun);
}
```

Output:

```text
unbounded: x = [1.0000000035355825, 0.0] success = true f = 0.25
bounded:   x = [1.0, 0.0] success = true f = 1.25
```

## Expected

Both minimizers are (1, 0.5) (analytic), with f = 0 and 1. SciPy 1.18.1 Powell (xtol 1e-8,
ftol 1e-12) returns [1.0, 0.4999999999999999] and [0.9999999999999994, 0.4999999897978242].

## Notes

- Root cause (`src/unconstrained/powell.rs`, `line_search_powell`): line 235 probes other steps
  only when phi(1) > phi(0) strictly; when phi(1) == phi(0), line 261 (`if fb >= fa`) returns a
  zero step, and the outer loop (about line 79) sees no displacement and returns
  `success: true`. Using `>=` at line 235, or bracketing as SciPy's Brent bracket does, avoids
  it. The golden-section stop `const TOL: f64 = 1e-8` (line 298) is absolute in the step: for
  x* = (1e-3, 2e-3) the relative error is 5.5e-7 (SciPy 2.9e-15).
- Off-grid (part 63d scratch scan, splitmix64 seed 63, 2,000 problems sum (x_i - c_i)^2 from 0,
  n in {2, 3, 4}): with c_i on the grid k/4, the 621 problems with some |c_i| = 0.5 all fail
  and no other; with c_i uniform in (-2, 2), 0 of 2,000 fail.
- Gap-map row `scipy.optimize.fmin_powell` (`docs/gap-map/spot-checks.csv`).
