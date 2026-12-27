# 317: scirs2-stats HausmanTest has an approximate p-value, and four more tests have no small ones

- **Crate / version:** scirs2-stats 0.6.6 (`panel::HausmanTest`; also the tests of over-identifying restrictions in `econometrics` and `causal::instrumental_variables`, the Durbin-Wu-Hausman test there, the test of parallel trends in
  `causal::difference_in_differences` and `compositional::neutrality_test`; without default features)
- **Severity:** high (silently wrong: p = 0.0472 instead of 0.05, and 2.6e-6 instead of 5.7e-7; the other tests alone: 0 below 1e-16)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) `HausmanTest`: every statistic; up to 16% off for one coefficient at ordinary p-values, a factor of 4.6 at 5.7e-7, more further out; less for many coefficients. (2) The other tests return 1 - P: relative error
  about 1e-16 / p, and p-values below 1e-16 are 0. `neutrality_test` has another 1e-8 of error.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_stats::panel::{FEResult, HausmanTest, REResult};
fn main() {
    // One coefficient; the estimates differ by `difference` standard errors
    let v = |x: f64| Array1::from(vec![x]);
    for difference in [0.0, 0.1, 1.0, 1.96, 2.6, 5.0, 10.0] {
        let fe = FEResult {
            coefficients: v(difference), std_errors: v(1.0), t_stats: v(0.0), f_stat: 0.0, f_pvalue: 1.0, r2_within: 0.0,
            r2_between: 0.0, r2_overall: 0.0, n_obs: 0, n_entities: 0, residuals: v(0.0), fitted: v(0.0),
            entity_effects: None, time_effects: None,
        };
        let re = REResult {
            coefficients: v(0.0), std_errors: v(0.0), t_stats: v(0.0), sigma2_epsilon: 0.0, sigma2_u: 0.0, theta: 0.0,
            r2_overall: 0.0, fitted: v(0.0), residuals: v(0.0), blups: v(0.0), n_obs: 0, n_entities: 0,
        };
        let r = HausmanTest::test(&fe, &re).unwrap();
        println!("H = {:?}: p = {:?}", r.h_stat, r.p_value);
    }
}
```

Output:

```text
H = 0.0: p = 1.0
H = 0.010000000000000002: p = 0.8835440087332047
H = 1.0: p = 0.31867594411696853
H = 3.8415999999999997: p = 0.04722068347116644
H = 6.760000000000001: p = 0.009110231223931757
H = 25.0: p = 2.6460433094305185e-6
H = 100.0: p = 1.238661490264107e-16
```

## Expected

| H, 1 coefficient | Crate, p | mpmath (true value) | SciPy (`chi2.sf`) |
|---|---|---|---|
| 0.01 | 0.8835440087332047 | 0.920344325445942 | 0.920344325445942 |
| 1 | 0.31867594411696853 | 0.3173105078629141 | 0.31731050786291115 |
| 3.8416 | 0.04722068347116644 | 0.04999579029644086 | 0.049995790296440884 |
| 6.76 | 0.009110231223931757 | 0.009322376047437502 | 0.009322376047437499 |
| 25 | 2.6460433094305185e-6 | 5.733031437583878e-7 | 5.733031437583875e-7 |
| 100 | 1.238661490264107e-16 | 1.523970604832105e-23 | 1.5239706048320995e-23 |

## Fix

Milestone 14, part 130 (2026-12-27): [the sixth scirs2-stats patch](../fixes/scirs2-stats/0006-Fix-the-F-distribution-Student-s-t-quantiles-and-tes.patch), held, not submitted (rule 8). All of them call `chi2_sf` of scirs2-core, and their own incomplete gamma functions are gone. `HausmanTest` is checked on the 165 points of
`gamma_sf` that are chi-square tails for 1 to 40 degrees of freedom: all pass ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), worst 7.5e-15 (tolerance 5e-13). The other tests are not in the fix crate, because each needs a whole model
fit around the one line that changes; the crate's own tests of them pass.

Off-grid (scratch scan, seed 13101): 720 random pairs of a statistic and 1 to 30 degrees of freedom, for a copy of each module's own function. More than 1e-12 off: 639 (`HausmanTest`), 521 (`compositional`), 251 (`econometrics` and the over-identification test there).
`chi2_sf` is right at all of them.

## Notes

- Root cause: `chi2_upper_tail_pvalue` in `src/panel/random_effects.rs` is the approximation of Wilson and Hilferty, which the comment says and the documentation of the test does not. The other modules each have a series and a continued fraction of the incomplete gamma function and
  subtract from 1. scirs2-core has had the right function all along.
- Right as they are: `survival::cox`, `survival::competing_risks` and `survival::kaplan_meier`. `src/time_series` has the same fault in the Ljung-Box test, but the module is not part of the crate (no `mod` line names it).
- Two more p-values of the same kind belong to random draws, so no dataset can hold them: the Jarque-Bera p-value of a bootstrap distribution (`advanced_bootstrap`) and `posterior_p_value` (`bayesian_advanced`) were 1 - P. For twelve values with one outlier and 1,000 resamples, the release gives p = 0 for the
  statistics 127.3, 150.3, 269.3 and 453.2 of four seeds, where exp(-JB / 2) is 2.3e-28 to 4.0e-99. The Anderson-Darling statistic beside it was infinite with a value 8.3 standard deviations above the mean. The [seventh patch](../fixes/scirs2-stats/0007-Give-every-correlation-the-same-values-and-NaN-besid.patch) uses the upper tails;
  the crate's own tests compare the first and the third with mpmath to 1e-12.
- Left as they are: `f_pvalue` of the panel models, whose documentation calls it an approximation, and the chi-square approximation to F in the test of parallel trends.
- Checklist step 2: `gamma_sf` and its route were there and tested before.
- List `HAUSMAN_TEST` in `crates/check-scirs2-stats/src/expected.rs`: 146 of 165 points.
- Nothing was sent to the crate's authors.
