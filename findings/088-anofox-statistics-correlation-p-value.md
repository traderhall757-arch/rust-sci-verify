# 088: anofox-statistics pearson/spearman p-values are 0 for near-perfect correlation and lose digits elsewhere

- **Crate / version:** anofox-statistics 0.10.1 (`correlation::pearson`, `correlation::spearman`);
  the t tail comes from statrs 0.18.0 (`StudentsT::sf`)
- **Severity:** high (silently wrong: p = 0 where the true p-value is 1.8e-8)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** p is set to 0 whenever |1 - r^2| < 1e-15, even when the true p-value
  is far from 0; elsewhere p has relative errors up to about 2e-12 (allowance
  max(1e-13, 4 x SciPy's error)). The coefficients r and rho are accurate (worst 3.7e-15).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::correlation::pearson;
fn main() {
    let r = pearson(&[1.0, 2.0, 3.0], &[1.0, 2.0, 3.0 + 1e-7], None).unwrap();
    println!("n3: r = {:?} p = {:?}", r.estimate, r.p_value);
    let x: Vec<f64> = (0..100).map(|i| ((i * 37) % 101) as f64).collect();
    let y: Vec<f64> = (0..100).map(|i| ((i * 53 + 11) % 89) as f64 + 0.25 * ((i * 37) % 101) as f64).collect();
    println!("n100: p = {:?}", pearson(&x, &y, None).unwrap().p_value);
}
```

## Expected

| Input | Crate p | mpmath p (true value) | SciPy p |
|---|---|---|---|
| x = [1, 2, 3], y = [1, 2, 3 + 1e-7] | 0 | 1.837762889843518e-08 | 1.8972747694479864e-08 (3.2% off) |
| n = 100 integer data above | 0.0003753770638623215 (error 2.3e-13) | 0.0003753770638622354 | 0.0003753770638622368 (error 3.7e-15) |

mpmath: r from exact sums of the double inputs, then the two-sided t tail
2 I_{n'/(n'+t^2)}(n'/2, 1/2) with n' = n - 2 via `mpmath.betainc(regularized=True)`, which
agrees with the repository's tested `_mp_beta_sf` route at 50 and 100 digits.

## Notes

- Root cause: `src/correlation/pearson.rs:81` (and the same test in `spearman.rs`) sets
  t to infinity, so p = 0, whenever |1 - r^2| < 1e-15, instead of computing t; the remaining error comes from
  `src/utils/dist.rs:50`, which calls statrs 0.18.0 `StudentsT::sf`, whose `beta_reg`
  prefactor (`src/function/beta.rs:150`) loses digits (finding 010 describes that statrs bug in 0.19.1; 0.18.0 has the same code).
- Off-grid (scratch scans): seed 6301, 300 random data sets: worst p error 2.26e-12 (SciPy
  6.3e-13), 82 beyond the allowance; seed 6302, near-perfect correlations: 124 p = 0 results,
  13 of them beyond 4 x SciPy's error. Spearman, seed 6304, 150 sets: rho exact, p worst
  1.18e-12, 34 beyond the allowance (gap-map verdict "inaccurate").
- Spearman also returns rho = 0, p = 1 for constant input (`spearman.rs:62`), where SciPy
  returns NaN; recorded as a convention difference, not counted as an error here.
- Gap-map rows `scipy.stats.pearsonr` (wrong) and `scipy.stats.spearmanr` (inaccurate).
