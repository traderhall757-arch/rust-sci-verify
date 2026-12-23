# 088: anofox-statistics pearson and spearman p-values lose digits near |r| = 1 and drop to 0

- **Crate / version:** anofox-statistics 0.10.1 (`correlation::pearson`, `correlation::spearman`)
- **Severity:** high (silently wrong: p = 0 where the true p-value is 1.8e-8)
- **Status:** approved (Claude, checklist complete, 2026-12-23); draft from the part 63 spot check (2026-12-11) until part 96 added the `pearsonr`, `pearsonr_near` and `spearmanr` datasets
- **Affected inputs:** samples whose 1 - r^2 is below about 1e-2. The p-value's relative error grows
  about as (n / 2) 1e-16 / (1 - r^2): about 1e-11 at 1 - r^2 = 1e-4, 1e-7 at 1e-8, 1e-3 at 1e-12, and p is 0
  whenever the computed 1 - r^2 is below 1e-15. For `spearman` this needs nearly sorted data
  (n from about 33). The coefficients r and rho are accurate everywhere, apart from finding 169.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::correlation::{pearson, spearman};
fn main() {
    let r = pearson(&[1.0, 2.0, 3.0], &[1.0, 2.0, 3.0 + 1e-7], None).unwrap();
    println!("n = 3, 1e-7 off a line: r = {:?}, p = {:?}", r.estimate, r.p_value);
    let r = pearson(&[1.0, 2.0, 3.0, 4.0], &[1.0, 2.0, 3.0, 4.0 + 1e-6], None).unwrap();
    println!("n = 4, 1e-6 off a line: r = {:?}, p = {:?}", r.estimate, r.p_value);
    let x: Vec<f64> = (0..100).map(f64::from).collect();
    let mut y = x.clone();
    y.swap(0, 1);
    let r = spearman(&x, &y, None).unwrap();
    println!("n = 100, two swapped: rho = {:?}, p = {:?}", r.estimate, r.p_value);
}
```

Output:

```text
n = 3, 1e-7 off a line: r = 0.9999999999999996, p = 0.0
n = 4, 1e-6 off a line: r = 0.99999999999997, p = 2.997602166487978e-14
n = 100, two swapped: rho = 0.99998799879988, p = 3.4480658730759055e-228
```

## Expected

| Input | Crate p | mpmath p (true value) | SciPy p |
|---|---|---|---|
| x = [1, 2, 3], y = [1, 2, 3 + 1e-7] | 0 | 1.837762889843518e-08 | 1.8972747694479864e-08 (also wrong) |
| x = [1, 2, 3, 4], y = [1, 2, 3, 4 + 1e-6] | 2.997602166487978e-14 | 2.999998200839342e-14 | 2.9976021664879227e-14 (also wrong) |
| spearman, 0..99 with the first two swapped | 3.4480658730759055e-228 | 3.448065872919154e-228 | 3.448065874529638e-228 (also wrong) |

SciPy 1.18.1 forms 1 - r^2 from the rounded r too, so the second opinion is a second mpmath
route: the integral of the null density of r, (1 - u^2)^((n - 4) / 2) / B(1/2, (n - 2) / 2).

## Notes

- Root cause: `src/correlation/pearson.rs:89` and `spearman.rs:81` compute `1.0 - r * r` from the
  rounded r, which loses 2^-53 / (1 - r^2), and `:81` / `:74` replace t by infinity (p = 0) when
  the result is below 1e-15. The data determine 1 - r^2 much better: formed from the residuals of
  the regression line it is off by only about 2^-53 / sqrt(1 - r^2)
  (`test_a_careful_double_evaluation_meets_the_pearsonr_tolerances`), and for ranks it is a ratio
  of whole numbers. The cut-off does make samples exactly on a line right: p = 0 at n = 3, where
  SciPy returns 1.3e-8.
- **Corrections to the draft:** it blamed statrs's `StudentsT::sf` (finding 010) for the digits
  lost away from |r| = 1. With moderate correlation no error exceeds what rounding the sums of
  the data can cost any method (seed 9608 below); the errors beyond that come from
  `1.0 - r * r`. And constant input is not a
  convention difference: a finite value where the coefficient is undefined is crate wrong
  (`docs/conventions.md`), now finding 170.
- Checklist step 2 (part 96): `_mp_corr_test` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the centred formula for r, the null density of r
  itself for the p-value (closed forms for n = 3 and 4, quadrature above), and a plain double
  evaluation that stays inside the tolerances.
- On the datasets (two-sided points only: the crate has no one-sided test) `pearson` fails 5 of
  61 points of `pearsonr` this way (c = 0.01; 3.2e-12 to 1.4e-11, tolerance 1e-12) and all 16 of
  `pearsonr_near` (0 at 7 of them), `spearman` 2 of 59 (100 ranks, two swapped; 4.5e-11);
  lists `PEARSON_LINE`, `PEARSON_NEAR` and `SPEARMAN_SWAPPED` in
  `crates/check-anofox-statistics/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9601, 1,500 samples of n = 3 to 50,
  y = +-x + d noise, d = 10^U(-8, 1.5): 1,024 fail, 68 of them with p = 0 (the largest true p
  among these 1.5e-8); 3 of the 392 with 1 - r^2 above 1e-2 fail (worst 1.4e-12). Seed 9602, 599
  nearly sorted rank samples (n to 300): 138 fail (worst 4.0e-10), all with 1 - |rho| below 0.0025.
  Seed 9608, 500 samples with n = 32 to 1000 and moderate correlation: none fails.
- Gap-map rows `scipy.stats.pearsonr` and `scipy.stats.spearmanr`.
- No patch is written here; nothing was sent to the crate's authors.
