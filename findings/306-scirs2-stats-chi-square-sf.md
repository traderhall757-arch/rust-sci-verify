# 306: scirs2-stats ChiSquare sf loses digits for many degrees of freedom

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::ChiSquare::sf`; without default features)
- **Severity:** low (inaccuracy: 7e-10 at 2e6 degrees of freedom, 7.3e-6 at 1e10; right at up to 200)
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** about 1,000 or more degrees of freedom, more with their number. One value below 2.2e-308 (5e-324 to 2.2e-308 are doubles with fewer digits) is 0.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::ChiSquare;
fn main() {
    for (df, x) in [(2e3, 2e3), (2e4, 2e4), (2e6, 2e6), (2e6, 2.02e6), (1e8, 1e8), (1e10, 1e10)] {
        println!("df = {df:e}, x = {x:e}: sf {:?}", ChiSquare::new(df, 0.0, 1.0).unwrap().sf(x));
    }
}
```

Output:

```text
df = 2e3, x = 2e3: sf 0.49579475582027455
df = 2e4, x = 2e4: sf 0.4986701916648001
df = 2e6, x = 2e6: sf 0.4998670195812436
df = 2e6, x = 2.02e6: sf 1.060699748837615e-23
df = 1e8, x = 1e8: sf 0.4999811811600716
df = 1e10, x = 1e10: sf 0.5000017871782507
```

## Expected

| df | x | Crate sf | mpmath (true value) | SciPy |
|---|---|---|---|---|
| 2e3 | 2e3 | 0.49579475582027455 | 0.4957947558197845 | 0.4957947558197845 |
| 2e4 | 2e4 | 0.4986701916648001 | 0.4986701916600448 | 0.4986701916600448 |
| 2e6 | 2e6 | 0.4998670195812436 | 0.4998670192391274 | 0.4998670192391274 |
| 2e6 | 2.02e6 | 1.060699748837615e-23 | 1.0606997477586902e-23 | 1.0606997477586818e-23 |
| 1e8 | 1e8 | 0.4999811811600716 | 0.49998119368054633 | 0.49998119368054633 |
| 1e10 | 1e10 | 0.5000017871782507 | 0.4999981193680548 | 0.4999981193680548 |

## Fix

Milestone 14, part 129 (2026-12-27): [the third scirs2-stats patch](../fixes/scirs2-stats/0003-Fix-the-chi-square-t-rank-ANOVA-and-Tukey-tests.patch), held, not submitted (rule 8). `sf` takes scirs2-core's `gammainc::chi2_sf`, which the `Gamma` distribution of
the crate already uses. Fixed in full: checked as `scirs2_stats_fix::distributions::chi_square::ChiSquare::sf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 538 points pass (22 failed), worst 2.6e-15 (tolerance 5e-13).

Off-grid (scratch scan, seed 12905): 1,500 cdf and sf values from 0.1 to 1e6 degrees of freedom: within 7.3e-15. `sf` takes 80 instead of 50 ns at 10 degrees of freedom and 160 instead of 290 at 1e4.

## Notes

- Root cause: `src/distributions/chi_square.rs` calls statrs's `gamma_ur(df / 2, x / 2)`, whose prefactor x^a e^-x / Gamma(a) is formed from logarithms of size a ([finding 012](012-statrs-gamma-cdf.md) is about its other tail).
- Checklist step 2: `_mp_gamma_sf` in `reference/rsv_reference/functions.py`, the dataset `gamma_sf` with its tests; the chi-square distribution with df = 2a at 2x.
- List `CHI2_SF` in `crates/check-scirs2-stats/src/expected.rs`: 21 points with 2,000 or more degrees of freedom, and the subnormal value 2.5e-316 at 10.
- Nothing was sent to the crate's authors.
