# 209: scirs2-stats MultivariateNormal::logpdf is infinite when the determinant overflows or underflows

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::multivariate::normal::MultivariateNormal::logpdf`; also `pdf`; without default features)
- **Severity:** high (silently wrong: infinity, also for ordinary variances, where the true value is a moderate number)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** covariances with |log10 det Sigma| above about 308, which d variables of variance v reach at d |log10 v| = 308: 100 variables with a standard deviation of 0.01 are enough. Between 1e-308 and 1e-324 the determinant is subnormal and digits are lost. Elsewhere
  the function is right, also for nearly collinear variables.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_stats::distributions::multivariate::normal::MultivariateNormal;
fn main() {
    // Independent variables with the same variance, at the mean: -(d / 2) ln(2 pi variance).
    for (d, variance) in [(50, 1e-4), (100, 1e-4), (100, 1e4)] {
        let mvn = MultivariateNormal::new(Array1::zeros(d), Array2::eye(d) * variance).unwrap();
        let x = Array1::zeros(d);
        println!("d = {d}, variance {variance:e}: logpdf = {:?}, pdf = {:?}", mvn.logpdf(&x), mvn.pdf(&x));
    }
}
```

Output:

```text
d = 50, variance 1e-4: logpdf = 184.31158263917095, pdf = 1.1104609502816116e80
d = 100, variance 1e-4: logpdf = inf, pdf = inf
d = 100, variance 1e4: logpdf = -inf, pdf = 0.0
```

## Expected

| Case | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| d = 50, variance 1e-4 | 184.31158263917095 | 184.31158263917092 | 184.31158263917092 |
| d = 100, variance 1e-4 | inf | 368.62316527834184 | 368.62316527834184 |
| d = 100, variance 1e4 | -inf | -552.4108719192764 | -552.4108719192765 |

At the mean of independent variables the log-density is -(d / 2) log(2 pi v). The density itself, exp(368.6) = 1.2e160, is a double too.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). The distribution keeps the sum of the logarithms of the
Cholesky factor's diagonal in place of the determinant, and `logpdf`, `pdf` and `entropy` use it. Fixed in full: checked as `scirs2_stats_fix::distributions::multivariate::normal::MultivariateNormal::logpdf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 95 points of
`multivariate_normal_logpdf` pass (8 failed), worst 1.9e-15 (tolerance 1e-13), and all 40 of `multivariate_normal_logpdf_near` as before.

Off-grid (scratch scan, seed 13030): 399 distributions with 1 to 300 variables and variances from 1e-250 to 1e250: the release is wrong at 145, the fix at none (worst 1.2e-14).

## Notes

- Root cause: `src/distributions/multivariate/normal.rs:81-87` stores the determinant as the squared product of the Cholesky factor's diagonal, and `logpdf` takes its logarithm. The sum of the diagonal's logarithms has no such limit. The same mistake as in statrs ([finding 137](137-statrs-multivariate-normal-ln-pdf.md)),
  which also multiplies by (2 pi)^d.
- Checklist step 2 (part 101): `_mp_mvn_logpdf` in `reference/rsv_reference/functions.py` (determinant and quadratic form exactly, from Sigma = L D L' in fractions), tested in
  `reference/tests/test_functions.py` against mpmath's LU solve and determinant of the full matrix, sums of univariate normal log-densities, a chain of conditional densities, and a plain double
  evaluation (Cholesky factor, one triangular solve, sum of logarithms) that stays inside both tolerances.
- On `multivariate_normal_logpdf` 8 of the 95 points fail (`MVN_LOGPDF` in `crates/check-scirs2-stats/src/expected.rs`), all infinite; on `multivariate_normal_logpdf_near` none.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's exact route): seed 10105, 600 covariances of 1 to 4 variables with sizes 10^U(-5, 5), repeated to up to 120 dimensions: 88 infinite, 4 more off by 9e-13 to 1.2e-7 (determinants of 1e-315 to 1e-319), 508 right. |log10 det| is at least 310.7 at the infinite ones and at most 306.1 at the right ones;
  66 or more dimensions are needed at these sizes.
- Gap-map row `scipy.stats.multivariate_normal.logpdf`, where scirs2-stats is another full match, not named in part 62.
- Nothing was sent to the crate's authors.
