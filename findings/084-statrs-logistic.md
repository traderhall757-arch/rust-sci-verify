# 084: statrs logistic (expit) returns 0 where the true value is subnormal

- **Crate / version:** statrs 0.19.1 (`statrs::function::logistic::logistic`)
- **Severity:** low (only results below the smallest normal double, 2.2e-308, are affected;
  wrong under this repository's error metric, see `docs/conventions.md`)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** x < -709.78, where 1/(1+e^-x) is subnormal down to x = -745.13; error
  above 1e-6 for x in about (-722.2, -709.78).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
fn main() {
    for x in [-709.0, -709.8, -720.0] {
        println!("logistic({x}) = {:e}", statrs::function::logistic::logistic(x));
    }
}
```

Output: 1.2168e-308, 0e0, 0e0.

## Expected

| x | Crate | mpmath (true value) | SciPy expit |
|---|---|---|---|
| -709.8 | 0 | 5.467e-309 | 0 (same flush) |
| -720 | 0 | 2.03e-313 | 0 |

mpmath 1/(1+exp(-x)) at 50 and 100 digits; e^x / (1 + e^x) is a second route. SciPy flushes
the same way, so the second opinion is the second route.

## Notes

- Root cause: `src/function/logistic.rs:9`, `1.0 / ((-p).exp() + 1.0)`: `exp(-p)`
  overflows for p < -709.78. For negative p, `p.exp() / (1.0 + p.exp())` keeps the subnormal.
- Off-grid (scratch scan, `default_rng(63)`): x U(-760, -700), 400 points: 81 errors above
  1e-6, x in -722.2..-710.1. Elsewhere errors <= 1.9e-14.
- Gap-map row `scipy.special.expit`.
