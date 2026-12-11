# 113: argmin HagerZhangLineSearch errors on Beale and never ends on a scaled problem

- **Crate / version:** argmin 0.11.0 (`solver::linesearch::HagerZhangLineSearch`, used by `solver::quasinewton::BFGS`)
- **Severity:** medium (an error where the minimizer exists, and an endless loop)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** Beale's function from 198 of 200 random starts (error); f = sum (x_i/1e100 - (i + 1))^2 (endless loop). BFGS with `MoreThuenteLineSearch` solves both.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add argmin@=0.11.0 argmin-math@=0.5.1 --features argmin-math/ndarray_latest-nolinalg && cargo add ndarray@0.16
// argmin 0.11.0 BFGS + HagerZhangLineSearch on the Beale function from (1, 1); minimizer (3, 0.5).
use argmin::core::{CostFunction, Error, Executor, Gradient};
use argmin::solver::linesearch::HagerZhangLineSearch;
use argmin::solver::quasinewton::BFGS;
use ndarray::{array, Array1, Array2};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
static NONFINITE: AtomicUsize = AtomicUsize::new(0);
static CALLS: AtomicUsize = AtomicUsize::new(0);
struct Beale;
impl CostFunction for Beale {
    type Param = Array1<f64>;
    type Output = f64;
    fn cost(&self, x: &Array1<f64>) -> Result<f64, Error> {
        CALLS.fetch_add(1, Relaxed);
        if !x.iter().all(|v| v.is_finite()) { NONFINITE.fetch_add(1, Relaxed); }
        let (a, b) = (x[0], x[1]);
        Ok((1.5 - a + a * b).powi(2) + (2.25 - a + a * b * b).powi(2) + (2.625 - a + a * b.powi(3)).powi(2))
    }
}
impl Gradient for Beale {
    type Param = Array1<f64>;
    type Gradient = Array1<f64>;
    fn gradient(&self, x: &Array1<f64>) -> Result<Array1<f64>, Error> {
        let (a, b) = (x[0], x[1]);
        let (t1, t2, t3) = (1.5 - a + a * b, 2.25 - a + a * b * b, 2.625 - a + a * b.powi(3));
        Ok(array![
            2.0 * t1 * (b - 1.0) + 2.0 * t2 * (b * b - 1.0) + 2.0 * t3 * (b.powi(3) - 1.0),
            2.0 * t1 * a + 4.0 * t2 * a * b + 6.0 * t3 * a * b * b
        ])
    }
}
fn main() {
    if std::env::args().nth(1).as_deref() == Some("scaled") { scaled_hang(); }
    let solver = BFGS::new(HagerZhangLineSearch::new()).with_tolerance_grad(1e-10).unwrap();
    let res = Executor::new(Beale, solver)
        .configure(|s| s.param(array![1.0, 1.0]).inv_hessian(Array2::eye(2)).max_iters(5000))
        .run();
    match res {
        Ok(r) => println!("ok: {}", r),
        Err(e) => println!("err: {e}"),
    }
    println!("cost calls {}, cost calls at a non-finite x {}", CALLS.load(Relaxed), NONFINITE.load(Relaxed));
}

// Second case: f(x) = sum_i (x_i/1e100 - (i+1))^2, x0 = 0.5e100 (1,1,1); minimizer (1,2,3)e100.
static SC_CALLS: AtomicUsize = AtomicUsize::new(0);
static SC_NEW_X: AtomicUsize = AtomicUsize::new(0);
static LAST: std::sync::Mutex<Vec<f64>> = std::sync::Mutex::new(Vec::new());
struct Scaled;
impl CostFunction for Scaled {
    type Param = Array1<f64>;
    type Output = f64;
    fn cost(&self, x: &Array1<f64>) -> Result<f64, Error> {
        SC_CALLS.fetch_add(1, Relaxed);
        let mut last = LAST.lock().unwrap();
        if last.as_slice() != x.as_slice().unwrap() { SC_NEW_X.fetch_add(1, Relaxed); *last = x.to_vec(); }
        Ok((0..3).map(|i| (x[i] / 1e100 - (i as f64 + 1.0)).powi(2)).sum())
    }
}
impl Gradient for Scaled {
    type Param = Array1<f64>;
    type Gradient = Array1<f64>;
    fn gradient(&self, x: &Array1<f64>) -> Result<Array1<f64>, Error> {
        Ok(Array1::from_iter((0..3).map(|i| 2.0 * (x[i] / 1e100 - (i as f64 + 1.0)) / 1e100)))
    }
}
pub fn scaled_hang() {
    std::thread::spawn(|| {
        let solver = BFGS::new(HagerZhangLineSearch::new()).with_tolerance_grad(2e-110).unwrap();
        let r = Executor::new(Scaled, solver)
            .configure(|s| s.param(Array1::from_elem(3, 0.5e100)).inv_hessian(Array2::eye(3)).max_iters(5000))
            .run();
        println!("scaled finished: {:?}", r.map(|r| r.state.best_param));
    });
    std::thread::sleep(std::time::Duration::from_secs(5));
    let a = (SC_CALLS.load(Relaxed), SC_NEW_X.load(Relaxed));
    std::thread::sleep(std::time::Duration::from_secs(5));
    let b = (SC_CALLS.load(Relaxed), SC_NEW_X.load(Relaxed));
    println!("scaled after 5 s: {} cost calls ({} at a new x); after 10 s: {} cost calls ({} at a new x); still running",
        a.0, a.1, b.0, b.1);
    std::process::exit(0);
}
```

Output:

```text
$ cargo run --release
err: Potential bug: "`HagerZhangLineSearch`: Reached unreachable point in `update` method.". This is potentially a bug. Please file a report on https://github.com/argmin-rs/argmin/issues
cost calls 36, cost calls at a non-finite x 9
$ cargo run --release -- scaled
scaled after 5 s: 30775231 cost calls (30775228 at a new x); after 10 s: 61336302 cost calls (61336299 at a new x); still running
```

## Expected

| Input | Crate (HagerZhang) | mpmath (true value) | SciPy `fmin_bfgs` |
|---|---|---|---|
| Beale from (1, 1) | error | (3, 0.5) | (3, 0.5), error 1.65e-13 |
| scaled, x0 = 0.5e100 (1, 1, 1) | no result (endless loop) | (1, 2, 3) x 1e100 | ends at a point 0.83 off |

The minimizers are exact (Beale's is (3, 0.5); the scaled problem's is ((i + 1) 1e100));
`mpmath.findroot` on the gradient at 50 and 100 digits confirms them. The crate's BFGS with
`MoreThuenteLineSearch` reaches Beale's minimizer to 1.57e-14 and the scaled one in 2
iterations to 3.2e-16, so the expected values are within its reach.

## Notes

- Root cause (`src/solver/linesearch/hagerzhang.rs`): `secant` (line 373) computes
  `(a_x * b_g - b_x * a_g) / (b_g - a_g)`, NaN when `b_g == a_g`, which matches the 9 cost
  calls at a non-finite x; line 387 uses it as `c_x`; the U0 test (325) does not catch NaN,
  U1 to U3 are false for NaN, and the call falls through to the error at 365-368. The loop:
  BFGS runs the line search in an inner `Executor` with no iteration limit
  (`src/solver/quasinewton/bfgs.rs:231-239`), and the Hager-Zhang stop test (627-640) is
  never met on the scaled problem.
- Off-grid (part 63c scratch scan): 200 starts from splitmix64 seeded 63. Beale, starts
  uniform in [-4.5, 4.5]^2: HagerZhang errs on 198 and reaches (3, 0.5) on 2; MoreThuente
  reaches (3, 0.5) on 136, Beale's valley toward x = -inf on 63 (stopped by the default cost
  tolerance) and errs on 1. Rosenbrock in 2-D, starts in [-2, 2]^2: both line searches 200
  of 200 right.
- Gap-map row `scipy.optimize.fmin_bfgs` (`docs/gap-map/spot-checks.csv`).
