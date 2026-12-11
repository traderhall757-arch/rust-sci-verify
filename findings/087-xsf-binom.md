# 087: xsf binom loses accuracy for tiny |n| with non-integer k

- **Crate / version:** xsf 0.7.0 (`xsf::binom(n, k)`, real arguments)
- **Severity:** low (tiny inaccuracy: worst 1.0e-9 relative)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** |n| from about 5e-13 to 3.7e-8 with non-integer k of order 1; errors up
  to 1.0e-9 (allowance 1e-13). Integer, negative, ordinary and huge n (to 1e300) pass.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
fn main() {
    for (n, k) in [(1e-9, 0.5), (1e-6, 0.5)] {
        println!("binom({n:e}, {k}) = {:?}", xsf::binom(n, k));
    }
}
```

## Expected

| Input (n, k) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1e-9, 0.5) | 0.6366197730780055 | 0.6366197732501238 | 0.6366197730780055 (same error) |

mpmath: `mpmath.binomial` and the gamma ratio Gamma(n+1) / (Gamma(k+1) Gamma(n-k+1)) agree at
50 and 100 digits; SciPy has the same error, so the second opinion is the second route.

## Notes

- Root cause: `src/xsf/binom.rs:116-126`: the branch for k > 1e8 |n| applies a two-term
  large-k asymptotic expansion (DLMF 5.11.13) even when k is of order 1. It is a translation
  of SciPy's code.
- Off-grid (scratch scan, `default_rng(63)`): n = 10^U(-15, -2), non-integer k U(0, 5),
  300 points: 83 beyond the allowance, worst 1.01e-9, none above 1e-6.
- Gap-map row `scipy.special.binom` (verdict "inaccurate").
