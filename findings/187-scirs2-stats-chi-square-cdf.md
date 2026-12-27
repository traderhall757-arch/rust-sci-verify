# 187: scirs2-stats chi-square tests give wrong p-values, because ChiSquare::cdf is wrong above its mean

- **Crate / version:** scirs2-stats 0.6.6 (`chi2_independence`, `chi2_yates`, `contingency::chi2_contingency`; `distributions::ChiSquare::cdf`; without default features)
- **Severity:** high (silently wrong: 0.0089 instead of 0.0098, 0.0757 instead of 0.05 at 10 degrees of freedom, 0 instead of 1e-29)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every table whose statistic is at least the degrees of freedom + 2, except with 2 degrees of freedom (there only p below about 1e-3
  loses digits, from 1 - cdf). So with 1 degree of freedom every p-value below 0.083 is wrong, with 10 every one below 0.28.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::contingency::chi2_contingency;
use scirs2_stats::distributions::ChiSquare;
use scirs2_stats::{chi2_independence, chi2_yates};
fn main() {
    let t = array![[20i64, 10], [10, 20]]; // statistic 20 / 3
    let r = chi2_independence::<f64, i64>(&t.view()).unwrap();
    println!("chi2_independence: {:?}, p = {:?}", r.statistic, r.p_value);
    let r = chi2_yates::<f64, i64>(&t.view()).unwrap();
    println!("chi2_yates: {:?}, p = {:?}", r.statistic, r.p_value);
    let r = chi2_contingency(&t.mapv(|v| v as f64).view(), false, None).unwrap();
    println!("chi2_contingency: {:?}, p = {:?}", r.0, r.1);
    // The usual 5% points, and a table far from independence.
    for (df, x) in [(1.0, 3.841458820694124), (4.0, 9.487729036781154), (10.0, 18.307038053275146)] {
        let d = ChiSquare::<f64>::new(df, 0.0, 1.0).unwrap();
        println!("df {df}, x {x}: 1 - cdf = {:?}, sf = {:?}", 1.0 - d.cdf(x), d.sf(x));
    }
    let r = chi2_independence::<f64, i64>(&array![[90i64, 10], [10, 90]].view()).unwrap();
    println!("[[90, 10], [10, 90]]: {:?}, p = {:?}", r.statistic, r.p_value);
}
```

Output:

```text
chi2_independence: 6.666666666666667, p = 0.00891390439720352
chi2_yates: 5.4, p = 0.01800256052149296
chi2_contingency: 6.666666666666667, p = 0.00891390439720352
df 1, x 3.841458820694124: 1 - cdf = 0.04351376137444629, sf = 0.050000000000000086
df 4, x 9.487729036781154: 1 - cdf = 0.05870494069627019, sf = 0.05000000000000006
df 10, x 18.307038053275146: 1 - cdf = 0.07572832431879684, sf = 0.04999999999999984
[[90, 10], [10, 90]]: 128.0, p = 0.0
```

## Expected

| Input | Crate p | mpmath (true value) | SciPy |
|---|---|---|---|
| [[20, 10], [10, 20]] | 0.00891390439720352 | 0.009823274507519249 | 0.009823274507519235 |
| the same with Yates' correction | 0.01800256052149296 | 0.020136751550346346 | 0.02013675155034633 |
| [[90, 10], [10, 90]] | 0 | 1.1224297172982926e-29 | 1.1224297172982905e-29 |
| 5% point, 1 degree of freedom | 0.04351376137444629 | 0.05 | 0.05 |
| 5% point, 10 degrees of freedom | 0.07572832431879684 | 0.05 | 0.05 |

The statistics are right.

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). `ChiSquare::cdf` takes scirs2-core's `gammainc::chi2_cdf`,
which also removes the exponential formula that stood in for every number of degrees of freedom within 0.001 of 2, and the p-values of the tests take the upper tail
`chi2_sf` instead of `1 - cdf`. Fixed in full: checked as `scirs2_stats_fix::tests::chi2_test::chi2_independence`, `chi2_yates` and `chi2_gof`, `contingency::chi2_contingency` and
`distributions::chi_square::ChiSquare::cdf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)): every point passes, worst 7.2e-15 for the tables, 1.3e-13 for `chi2_gof` (tolerance 5e-12) and 1.4e-15 for the cdf.

Off-grid (scratch scans, seed 12905): 2,400 tests of tables of up to 5 x 5 counts, 1,200 G-tests of the same kind, 800 tests of nearly equal counts and 1,500 cdf and sf values from 0.1 to 1e6 degrees of freedom: the fix is within 2.5e-13 everywhere;
the release is wrong at 1,546 of the 2,400 and at 648 of the 1,500 values. Other results that change with the cdf: the Jarque-Bera p-value of `advanced_bootstrap` and the posterior p-value of
`bayesian_advanced::diagnostics`, both towards the true value. `ppf` and `isf` do not use it ([finding 200](200-scirs2-stats-chi-square-isf.md)).

## Notes

- Root cause: `src/distributions/chi_square.rs:418`, `lower_incomplete_gamma`. For x >= a + 1 it evaluates the continued fraction of Q(a, x) by
  Lentz's method, but starts with `c = 1` instead of 1 / tiny (Lentz's C_0 is the infinite ratio left by a leading term of 0), so the first step
  takes C_1 = b_1 + a_1 instead of b_1 and every value is wrong. The same code in Python gives the crate's numbers digit for digit with
  c = 1 and the true ones with c = 1e30. The tests then use `1 - cdf`, which leaves 0 for p below about 1e-16. The crate's own `ChiSquare::sf` is right for these numbers
  of degrees of freedom ([finding 306](306-scirs2-stats-chi-square-sf.md) for large ones), so calling it would mend the tests.
- The cdf itself (checked in part 129): 79 of the 538 points of `gamma_cdf` fail, at 2a degrees of freedom and 2x; list `CHI2_CDF`: 62 from the continued fraction and 17 below or at the mean for a >= 1000, where the log gamma function loses digits. The G-test of `chi2_contingency` fails this way at 13 points of `chi2_contingency_g`; list `G_TEST_TAIL`.
- Checklist step 2 (part 98): `_mp_chi2_contingency` in `reference/rsv_reference/functions.py` (the statistic in exact fractions, the p-value
  as the regularized incomplete gamma function), tested in `reference/tests/test_functions.py` against N (sum O^2 / (R C) - 1),
  the 2 x 2 determinant formula, closed forms of the p-value and a plain double evaluation that stays inside the tolerance.
- On `chi2_contingency` 20 of 63 points fail this way in both forms of the test, two of them (2 degrees of freedom, whose cdf is a plain exponential) by only 1.7e-10; list `CONTINGENCY_TAIL` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9801, 5,987 random tables of 2 x 2 to 6 x 6 cells: 3,830 p-values are wrong, 3,809 of them by more than 1%, the
  largest p given as 0 is 3.9e-17, and 94 fall on the other side of 0.05.
- **`chi2_gof`** (checked in part 102) uses the same cdf: on the 98 points of `chisquare` with `ddof = 0` 23 p-values are wrong; list `CHI2_GOF`. For the counts 16, 18, 16, 14, 12, 30 it gives p = 0.05208049178548291, where mpmath gives
  0.042164386081607476 and SciPy 0.04216438608160744, so the mistake crosses the usual 5% line. Off-grid (scratch scan, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route): seed 10232, 900 tests of 2 to 20 classes: 778 p-values are wrong. Gap-map row `scipy.stats.chisquare`, where scirs2-stats is another full match.
- Gap-map row `scipy.stats.chi2_contingency`, where scirs2-stats is the other full match.
- Nothing was sent to the crate's authors.
