# 131: peroxide bisection reports "no root" on valid brackets when function values are tiny or huge

- **Crate / version:** peroxide 0.43.1 (`numerical::root::BisectionMethod`, `bisection!`)
- **Severity:** medium (an error instead of the root; finite results are always accurate)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** functions whose values near the root are below about 1e-152 in size (fa * fc underflows), brackets with a + b above f64::MAX (the midpoint overflows), and tol = 0 when a midpoint is an exact root.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add peroxide@=0.43.1
// peroxide 0.43.1 bisection on brackets with a sign change and a known root; tol is on |f(c)|.
// One dependency: peroxide = "=0.43.1" (anyhow is used through peroxide's re-export).
#[macro_use]
extern crate peroxide;
use peroxide::fuga::*;
use peroxide::fuga::anyhow::Result;

fn main() {
    // root 3e-300 in [1e-300, 1e-299]; tol = 1e-10 * root
    println!("{:?}", bisection!(|x: f64| x - 3e-300, (1e-300, 1e-299), 1100, 3e-310).map_err(|e| e.to_string()));
    // root 0.3 of 1e-200 * (x - 0.3) in [0, 1]; tol = 1e-10 * 0.3 * 1e-200
    println!("{:?}", bisection!(|x: f64| 1e-200 * (x - 0.3), (0.0, 1.0), 1100, 3e-211).map_err(|e| e.to_string()));
    // root 1.5e308 in [1e308, 1.7e308]
    println!("{:?}", bisection!(|x: f64| x / 1e308 - 1.5, (1e308, 1.7e308), 1100, 1.5e-10).map_err(|e| e.to_string()));
    // root 1 = first midpoint of [0, 2], tol = 0
    println!("{:?}", bisection!(|x: f64| x - 1.0, (0.0, 2.0), 1100, 0.0).map_err(|e| e.to_string()));
    // control: root 0.3 of x - 0.3 in [0, 1], tol = 3e-11
    println!("{:?}", bisection!(|x: f64| x - 0.3, (0.0, 1.0), 1100, 3e-11).map_err(|e| e.to_string()));
}
```

Output:

```text
Err("There is no root in the interval")
Err("There is no root in the interval")
Err("Not yet converge. Our guess is [inf]")
Err("There is no root in the interval")
Ok(0.29999999998835847)
```

## Expected

| Problem | Crate | True root (mpmath, 50 and 100 digits) | SciPy 1.18.1 `bisect`, xtol = 1e-10 x root |
|---|---|---|---|
| x - 3e-300 on [1e-300, 1e-299] | Err NoRoot | 3e-300 | 2.9999999999708964e-300 |
| 1e-200 (x - 0.3) on [0, 1] | Err NoRoot | 0.3 | 0.3000000000174623 |
| x / 1e308 - 1.5 on [1e308, 1.7e308] | Err NotConverge([inf]) | 1.5e308 | 1.4999999999417921e308 |
| x - 1 on [0, 2], tol 0 | Err NoRoot | 1 | 1.0 (xtol 1e-300; SciPy rejects 0) |

The roots are exact by construction.

## Notes

- Root cause (`src/numerical/root.rs`): the sign tests `fa * fc < 0.0` and `fb * fc < 0.0`
  (lines 576 and 579) underflow to 0 when both values are tiny, neither branch is taken, and
  line 583 returns `RootError::NoRoot`. Comparing signs instead avoids it. The same line fires
  when `fc == 0.0` and `tol == 0`, because the convergence test at line 574 is strict. The
  midpoint `(a + b) / 2.0` (lines 571 and 586) overflows to inf when a + b > f64::MAX;
  `a + (b - a) / 2.0` avoids it.
- Off-grid (part 63d scratch scan, splitmix64 seed 63, 10,000 problems f = s (x - r) on [0, 1],
  s = 10^U(-300, 300), r = U(0.05, 0.95), tol = 1e-10 r s): 2,444 errors, all with
  log10(s) <= -151.7, and no finite result beyond 1e-10.
- Gap-map row `scipy.optimize.bisect` (`docs/gap-map/spot-checks.csv`).
