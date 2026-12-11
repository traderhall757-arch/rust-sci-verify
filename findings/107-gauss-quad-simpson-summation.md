# 107: gauss-quad Simpson loses digits for large N from naive summation

- **Crate / version:** gauss-quad 0.3.2 (`simpson::Simpson::integrate`)
- **Severity:** low (inaccuracy: relative error up to 1.8e-9 against the exact Simpson sum)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** about 1.3e6 intervals and more with a near-constant integrand: relative error 2e-12 to 1.8e-9 against the exact composite Simpson sum on the crate's own nodes (allowance 1e-13); N up to 1e6 stays at or below 3.8e-14.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add gauss-quad@=0.3.2
use gauss_quad::simpson::Simpson;

fn main() {
    // usage: simpmin N s  -> Simpson with N intervals of f(x) = 1 + s*x on [0, 1]
    let a: Vec<String> = std::env::args().collect();
    let n: u32 = a[1].parse().unwrap();
    let s: f64 = a[2].parse().unwrap();
    let v = Simpson::new(n.try_into().unwrap()).integrate(0.0, 1.0, |x| 1.0 + s * x);
    let exact = 1.0 + s / 2.0; // Simpson is exact for linear f
    println!("{v:?} exact~{exact:?}");
}
```

Output:

```text
$ simpmin 10000000 1e-8
1.0000000050334086 exact~1.000000005
```

## Expected

| Input (f(x) = 1 + 1e-8 x on [0, 1]) | Crate | mpmath (true value) | SciPy `simpson` on the same samples |
|---|---|---|---|
| N = 1e6 | 1.0000000049999933 | 1.000000005 | |
| N = 1e7 | 1.0000000050334086 | 1.000000005 | 1.000000005 |
| N = 1e8 | 1.0000000067648538 | 1.000000005 | |

Composite Simpson is exact for linear f, so the exact sum is 1 + 5e-9 (mpmath at 50 and 100
digits). Second route: `math.fsum` of the crate's own f64 samples, with the nodes built as
the crate builds them, equals the exact value to 1e-16, so the whole error is in the
summation.

## Notes

- Root cause: `src/simpson/mod.rs:77-81` and `:85-89` sum the odd and even nodes with
  iterator `.sum()`, a sequential f64 sum. The parallel `par_integrate` (lines 105-131) was
  not checked.
- Off-grid (scratch scan, `default_rng(20261211)`): 40 draws of f = 1 + s x on [0, 1], N =
  round(10^U(5, 8.3)), s = 10^U(-10, 0), exact rational reference: 10 of 40 exceed 1e-13, worst
  5.2e-10 (N = 1.49e8); the smallest affected N is 1.29e6.
- Ordinary integrands are affected less (exp at N = 1e8: 6.4e-14). The error against the
  true integral is SciPy's at small N (3.5e-8 for exp at N = 10).
- Gap-map row `scipy.integrate.simpson` (inaccurate; partial: function form only, no
  sampled-data form or SciPy's even-sample rule).
