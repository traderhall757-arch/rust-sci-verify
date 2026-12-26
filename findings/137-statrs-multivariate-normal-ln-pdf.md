# 137: statrs MultivariateNormal::ln_pdf is infinite when (2 pi)^d det(Sigma) overflows or underflows

- **Crate / version:** statrs 0.19.1 (`distribution::MultivariateNormal::ln_pdf`)
- **Severity:** high (silently wrong: infinity, also for ordinary variances, where the true value is a moderate number); corrected from medium, as findings 007, 081 and 083 grade an infinity in place of a finite value
- **Status:** approved (Claude, checklist complete, 2026-12-24); draft since part 63d. Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 123, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** covariances where det Sigma or (2 pi)^d det Sigma is outside 1e-308 to 1.8e308. d variables of variance v reach that at d |log10 v| = 308 for small v and at d log10(2 pi v) = 308 for large v: 100 variables with a standard deviation of 0.01, 111 of variance 100, or 387 of
  variance 1. Between 1e-308 and 1e-324 digits are lost.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1 nalgebra@0.35
use nalgebra::DVector;
use statrs::distribution::{Continuous, MultivariateNormal};
// log pdf of N(0, s I) in d dimensions at (x, ..., x)
fn main() {
    for (d, s, xi) in [(100usize, 1.0, 0.0), (100, 1e-4, 0.0), (150, 100.0, 0.0), (400, 1.0, 0.0), (10, 1e-40, 1e-20), (10, 1e40, 1e20), (2, 1e200, 0.0)] {
        let mut cov = vec![0.0; d * d];
        for i in 0..d { cov[i * d + i] = s; }
        let mvn = MultivariateNormal::new(vec![0.0; d], cov).unwrap();
        println!("d={d} cov={s:e} I x={xi:e}: ln_pdf = {:?}", mvn.ln_pdf(&DVector::from_element(d, xi)));
    }
}
```

Output:

```text
d=100 cov=1e0 I x=0e0: ln_pdf = -91.89385332046727
d=100 cov=1e-4 I x=0e0: ln_pdf = inf
d=150 cov=1e2 I x=0e0: ln_pdf = -inf
d=400 cov=1e0 I x=0e0: ln_pdf = -inf
d=10 cov=1e-40 I x=1e-20: ln_pdf = inf
d=10 cov=1e40 I x=1e20: ln_pdf = -inf
d=2 cov=1e200 I x=0e0: ln_pdf = -inf
```

## Expected

| Case | mpmath (true value) | SciPy 1.18.1 `multivariate_normal.logpdf` |
|---|---|---|
| d = 100, Sigma = I, x = 0 | -91.89385332046727 | -91.89385332046727 |
| d = 100, Sigma = 1e-4 I, x = 0 | 368.62316527834184 | 368.62316527834184 |
| d = 150, Sigma = 100 I, x = 0 | -483.2285439298078 | -483.22854392980776 |
| d = 400, Sigma = I, x = 0 | -367.5754132818691 | -367.5754132818691 |
| d = 10, Sigma = 1e-40 I, x = 1e-20 | 446.3276332667624 | 446.3276332667624 |
| d = 10, Sigma = 1e40 I, x = 1e20 | -474.7064039308559 | -474.7064039308558 |
| d = 2, Sigma = 1e200 I, x = 0 | -462.3548956652185 | -462.3548956652185 |

-(d ln 2 pi + ln det Sigma + z^T Sigma^-1 z) / 2; for these cases a sum of univariate normal log-densities.

## Notes

- Root cause: `src/distribution/multivariate_normal.rs:63-68` builds the normalising constant `((2 pi)^d |det Sigma|)^(-1/2)` in linear space, where it overflows or underflows; line 524 takes its logarithm. Computing -(d ln 2 pi + ln det Sigma) / 2, with ln det Sigma from the diagonal of the Cholesky factor, avoids it.
- Corrected in part 101: the draft had looked at covariances of extreme size only, up to 10 dimensions. The number of dimensions alone is enough, also at variance 1, and a small determinant fails by itself, even where (2 pi)^d would make up for it. The draft's scan also missed the loss of digits for three
  strongly correlated variables, which has another cause ([finding 211](211-statrs-multivariate-normal-three-variables.md)).
- Checklist step 2 (part 101): `_mp_mvn_logpdf` in `reference/rsv_reference/functions.py` (determinant and quadratic form exactly, from Sigma = L D L' in fractions), tested in
  `reference/tests/test_functions.py` against mpmath's LU solve and determinant of the full matrix, sums of univariate normal log-densities, a chain of conditional densities, and a plain double
  evaluation (Cholesky factor, one triangular solve, sum of logarithms) that stays inside both tolerances.
- On `multivariate_normal_logpdf` 11 of the 95 points fail (`MVN_LN_PDF` in `crates/check-statrs/src/expected.rs`): 10 infinite, one NaN (variances of 1e200, where the 2 x 2 determinant is inf - inf).
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10105, 600 covariances of 1 to 4 variables with sizes 10^U(-5, 5), repeated to up to 120 dimensions: 111 infinite, 4 more off by 9e-13 to 1.2e-7 (subnormal determinants), 485 right; 60 or more dimensions are needed at these sizes.
  The scan of part 63d (numpy `default_rng(64)`, 200 cases, d = 1..10, Sigma = s (A A^T + d I) / d with s = 10^U(-80, 80)) gave 62 infinite and 138 within 2.2e-16.
- Gap-map row `scipy.stats.multivariate_normal.logpdf`.

## Fix

Part 123 (2026-12-26), part 10 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The determinant is the product of the squares of the diagonal of the Cholesky factor L, which the distribution holds already, kept as a number in [1, 2) and a power of two. `pdf` and `ln_pdf` both come from it, and where only the normalization leaves the range of `f64`,
`pdf` is still formed. The quadratic form is |L^-1 (x - mu)|^2, by one triangular solve instead of a product with Sigma^-1, whose entries overflow for variances below about 1e-308. `MultivariateStudent` with infinite degrees of freedom, which shares the code, changes with it. No signature changes.

- **On the data:** all 11 points of `multivariate_normal_logpdf` pass; the worst error of all 95 is 2.7e-16.
- **Off the grid** (seed 12304, together with finding 211): of 300 covariances with standard deviations from 1e-150 to 1e150 the release is wrong at 177 for `ln_pdf` and 89 for `pdf`, and of 300 with up to 200 variables at 78 and 54; the patch at none, within half of what a careful method may lose (`mvn_rounding_bound`).
- **Speed:** 26 ns instead of 49 for `ln_pdf` of 2 variables, 105 instead of 82 for 10, 1.6 us instead of 2.3 for 100; `pdf` about as long. With nalgebra's fixed-size types for 3 variables `pdf` takes 14 ns instead of 9.
- **Not changed:** `entropy` (skipped by the owner's decision) forms the same determinant and has no dataset. `MultivariateStudent` for finite degrees of freedom formed it too, until part 126 ([finding 284](284-statrs-multivariate-student-ln-pdf.md)).
