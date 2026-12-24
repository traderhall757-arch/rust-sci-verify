# 211: statrs MultivariateNormal::ln_pdf loses digits for three strongly correlated variables

- **Crate / version:** statrs 0.19.1 (`distribution::MultivariateNormal::ln_pdf`; the cause is in nalgebra 0.35.0, `determinant` of a 3 x 3 matrix)
- **Severity:** high (silent: 3.5e-7 off at correlations of 1 - 1e-6, 0.12% at 1 - 1e-8, 1% at 1 - 1e-10 and up to 29% there off the grid)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** exactly three variables whose correlations are all near 1 (in size). With 1 - r = e the error is about 2^-53 / e^2, the square of what the problem costs. One, two, four or more variables are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1 nalgebra@0.35
use nalgebra::DVector;
use statrs::distribution::{Continuous, MultivariateNormal};
fn main() {
    // d variables of variance 1 with the same correlation r = 1 - e, at the mean.
    for e in [1e-3, 1e-6, 1e-8, 1e-10] {
        for d in [2, 3, 4] {
            let cov = (0..d * d).map(|k| if k % (d + 1) == 0 { 1.0 } else { 1.0 - e }).collect();
            let mvn = MultivariateNormal::new(vec![0.0; d], cov).unwrap();
            println!("e = {e:e}, d = {d}: ln_pdf = {:?}", mvn.ln_pdf(&DVector::zeros(d)));
        }
    }
}
```

Output:

```text
e = 1e-3, d = 2: ln_pdf = 1.2696770453225983
e = 1e-3, d = 3: ln_pdf = 3.6019669795231173
e = 1e-3, d = 4: ln_pdf = 5.99310674578993
e = 1e-6, d = 2: ln_pdf = 4.723304872272974
e = 1e-6, d = 3: ln_pdf = 10.50939283428398
e = 1e-6, d = 4: ln_pdf = 16.354364898516486
e = 1e-8, d = 2: ln_pdf = 7.025889715550043
e = 1e-8, d = 3: ln_pdf = 15.09651792637682
e = 1e-8, d = 4: ln_pdf = 23.26211979917611
e = 1e-10, d = 2: ln_pdf = 9.328474766910727
e = 1e-10, d = 3: ln_pdf = 19.92246143279637
e = 1e-10, d = 4: ln_pdf = 30.1698749574215
```

## Expected

| Case | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| e = 1e-6, d = 3 | 10.50939283428398 | 10.50938914732089 | 10.509389146543732 |
| e = 1e-6, d = 4 | 16.354364898516486 | 16.354364898524782 | 16.35436489747007 |
| e = 1e-8, d = 3 | 15.09651792637682 | 15.114558998312866 | 15.114558953903948 |
| e = 1e-10, d = 3 | 19.92246143279637 | 19.71972910328535 | an error (it calls the matrix singular) |

SciPy is inside the dataset's tolerance at e = 1e-6. Second route: the determinant of the full matrix in mpmath at 60 digits gives the same doubles.

## Notes

- Root cause: statrs asks nalgebra for the determinant of Sigma (`src/distribution/multivariate_normal.rs:63`). For a 3 x 3 matrix nalgebra expands along the first row (`src/linalg/determinant.rs:38-56`): products of the size of the variances cancel down to a determinant of about 3 e^2, so its relative error is about 2^-53 / e^2.
  Larger matrices go through an LU decomposition, whose error is about 2^-53 / e. statrs already holds the Cholesky factor, whose diagonal gives the determinant with that smaller error.
- Confirmed with a copy of the formula: it gives the crate's value to the last digits at all 300 random matrices (seed 10109, e = 10^U(-9, -1)), and with the determinant from the Cholesky factor all 300 stay inside the bound of `mvn_rounding_bound`.
- Checklist step 2 (part 101): `_mp_mvn_logpdf` in `reference/rsv_reference/functions.py` (determinant and quadratic form exactly, from Sigma = L D L' in fractions), tested in
  `reference/tests/test_functions.py` against mpmath's LU solve and determinant of the full matrix, sums of univariate normal log-densities, a chain of conditional densities, and a plain double
  evaluation (Cholesky factor, one triangular solve, sum of logarithms) that stays inside both tolerances.
- On `multivariate_normal_logpdf_near` (tolerance 2e-10, what a Cholesky factor costs at e = 1e-6) all 8 points with 3 variables fail, by 1.7e-9 to 3.7e-7 (`MVN_LN_PDF_NEAR` in `crates/check-statrs/src/expected.rs`); the 32 with 2, 4, 5 and 6 variables pass, at most 6.2e-12 off.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10106, 200 covariances of three variables with standard deviations in (0.5, 2) and 1 - r in e (0.5, 1.5), points along the common line. Largest error: 4.0e-11 at e = 1e-2, 1.5e-9 at 1e-4, 1.0e-5 at 1e-6, 0.16 at 1e-8, 0.29 at 1e-10; outside the bound at 0 of 200 for e = 0.1, 117 at 1e-2 and at least 190 below.
  scirs2-stats stays within 1.8e-6 at e = 1e-10.
- Gap-map row `scipy.stats.multivariate_normal.logpdf`.
- No patch is written here; nothing was sent to the crate's authors.
