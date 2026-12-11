# 137: statrs MultivariateNormal::ln_pdf is infinite when (2 pi)^d det(Sigma) overflows or underflows

- **Crate / version:** statrs 0.19.1 (`distribution::MultivariateNormal::ln_pdf`)
- **Severity:** medium (infinite log-density where the true value is a moderate number)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** covariances with |log10((2 pi)^d det Sigma)| above about 308 (62 of 200 random cases); all other cases are within 2.2e-16.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1 nalgebra@0.35
use nalgebra::DVector;
use statrs::distribution::{Continuous, MultivariateNormal};
// log pdf of N(0, s I) in d dimensions at x; (2 pi)^d det overflows or underflows
fn main() {
    for (d, s, xi) in [(10usize, 1e-40, 1e-20), (10, 1e40, 1e20), (2, 1e-200, 0.0), (2, 1e200, 0.0)] {
        let mut cov = vec![0.0; d * d];
        for i in 0..d { cov[i * d + i] = s; }
        let mvn = MultivariateNormal::new(vec![0.0; d], cov).unwrap();
        println!("d={d} cov={s:e} I x={xi:e}: ln_pdf = {:?}", mvn.ln_pdf(&DVector::from_element(d, xi)));
    }
}
```

Output:

```text
d=10 cov=1e-40 I x=1e-20: ln_pdf = inf
d=10 cov=1e40 I x=1e20: ln_pdf = -inf
d=2 cov=1e-200 I x=0e0: ln_pdf = inf
d=2 cov=1e200 I x=0e0: ln_pdf = -inf
```

## Expected

| Case | mpmath (true value) | SciPy 1.18.1 `multivariate_normal.logpdf` |
|---|---|---|
| d = 10, Sigma = 1e-40 I, x = 1e-20 | 446.3276332667624 | 446.3276332667624 |
| d = 10, Sigma = 1e40 I, x = 1e20 | -474.70640393085586 | -474.7064039308558 |
| d = 2, Sigma = 1e-200 I, x = 0 | 458.6791415323998 | 458.6791415323998 |
| d = 2, Sigma = 1e200 I, x = 0 | -462.35489566521848 | -462.3548956652185 |

mpmath: -(d ln 2 pi + ln det Sigma + z^T Sigma^-1 z) / 2 with `lu_solve` and `det` at 50 digits,
the same at 100.

## Notes

- Root cause: `src/distribution/multivariate_normal.rs:63-68` builds the normalising constant
  `((2 pi)^d |det Sigma|)^(-1/2)` in linear space, where it overflows or underflows; line 524
  takes its logarithm. Computing -(d ln 2 pi + ln det Sigma) / 2 in log space avoids it.
- Off-grid (part 63d scratch scan, numpy `default_rng(64)`, 200 cases, d = 1..10,
  Sigma = s (A A^T + d I) / d with s = 10^U(-80, 80)): the 62 cases with
  |log10((2 pi)^d det Sigma)| above about 308 (smallest failing 312.2) are all +-inf; the other
  138 are within 2.2e-16.
- Gap-map row `scipy.stats.multivariate_normal.logpdf` (`docs/gap-map/spot-checks.csv`).
