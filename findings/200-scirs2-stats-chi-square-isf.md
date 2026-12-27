# 200: scirs2-stats ChiSquare isf gives wrong critical values at ordinary inputs

- **Crate / version:** scirs2-stats 0.6.6 (`ChiSquare`, `ContinuousCDF::isf`; without default features)
- **Severity:** high (silently wrong at ordinary inputs: the 5% critical value for 10 degrees of freedom is 13.58 instead of 18.31, which has a 19% tail)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every number of degrees of freedom but 2: errors of 0.1% to 47% for q between 0.001 and 0.5 and more outside. Infinity for q below about 1e-16, for every number of degrees of freedom. For 1 and 5 degrees of freedom, q within 0.001 of 0.05 (and of 0.01 for 1) gives a constant with 4 or 5 digits. `ppf` has the same formula.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::ChiSquare;
use scirs2_stats::traits::ContinuousCDF;
fn main() {
    for (df, q) in [(1.0, 0.05), (2.0, 0.05), (3.0, 0.05), (10.0, 0.05), (100.0, 0.05), (10.0, 0.5), (10.0, 0.999), (10.0, 1e-20)] {
        let d = ChiSquare::new(df, 0.0, 1.0).unwrap();
        println!("({df}, {q:e}) -> {:?}, sf there {:.4e}", d.isf(q).unwrap(), d.sf(d.isf(q).unwrap()));
    }
}
```

Output:

```text
(1, 5e-2) -> 3.841, sf there 5.0014e-2
(2, 5e-2) -> 5.99146454710798, sf there 5.0000e-2
(3, 5e-2) -> 4.933639229481607, sf there 1.7672e-1
(10, 5e-2) -> 13.575389048876506, sf there 1.9325e-1
(100, 5e-2) -> 111.12390375485539, sf there 2.1015e-1
(10, 5e-1) -> 9.777777777777777, sf there 4.6020e-1
(10, 9.99e-1) -> 4.690943492041179, sf there 9.1084e-1
(10, 1e-20) -> inf, sf there 0.0000e0
```

## Expected

| Input (df, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 0.05) | 3.841 | 3.841458820694126 | 3.8414588206941285 |
| (3, 0.05) | 4.933639229481607 | 7.81472790325118 | 7.814727903251178 |
| (10, 0.05) | 13.575389048876506 | 18.307038053275146 | 18.30703805327515 |
| (100, 0.05) | 111.12390375485539 | 124.34211340400408 | 124.34211340400408 |
| (10, 0.5) | 9.777777777777777 | 9.341817765591967 | 9.34181776559197 |
| (10, 0.999) | 4.690943492041179 | 1.4787434638356654 | 1.4787434638356654 |
| (10, 1e-20) | inf | 118.54144259104658 | 118.54144259104658 |

Printed tables give 18.307 for 10 degrees of freedom at 5%.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). `ppf` and a new `isf` are twice the quantile of the gamma
distribution, from scirs2-core's `standard_quantile`, each from the tail that is given. Fixed in full: checked as `scirs2_stats_fix::distributions::chi_square::ChiSquare` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 345 points of `chi2_isf` (304 failed) and all 432 of
`gamma_ppf` at twice the shape (381 failed) pass, worst 4.0e-14 (tolerance 2e-13). A quantile takes 1 to 4 microseconds; the approximation took 0.07.

Off-grid (scratch scan, seed 13022): 500 probabilities from 1e-300 to 1 with 0.1 to 1e5 degrees of freedom, each for `ppf` and for `isf`: the release is wrong at 483 and 500, the fix at none (worst 8.4e-15).

## Notes

- Root cause: `src/distributions/chi_square.rs`, `ContinuousDistribution::ppf`: "Wilson-Hilferty transformation". The approximation is df (1 - 2/(9 df) + z sqrt(2/(9 df)))^3 (Wilson and Hilferty, 1931); the code computes df (1 - 2/(9 df)) (1 + (2/9) z / sqrt(df))^3, with 2/9 where its square root 0.471 belongs and the first factor outside the cube. Even written correctly it would only be an approximation; nothing refines it against the cdf. df = 2 uses the exact logarithm; df = 1 and 5 return table constants for q near 0.05 and 0.01.
- `isf` is the trait's default (`src/traits.rs`), `ppf(1 - q)`: 1 - q rounds to 1 for small q, hence infinity.
- The crate's `Gamma::isf(df/2, scale 2)` is right for the same input at every normal q (finding 202).
- Checklist step 2 (part 99): `_mp_gamma_isf` and `_mp_chi2_isf` in `reference/rsv_reference/functions.py` (Newton's method on log Q, with q itself), tested in `reference/tests/test_functions.py` against the closed forms for a = 1 and 1/2, the finite sum for whole a, `mpmath.gammainc` and the separate `gamma_sf` route.
- On `chi2_isf` 304 of 330 points with q > 0 fail; list `CHI2_ISF` in `crates/check-scirs2-stats/src/expected.rs`. The 26 right ones are q = 1 (15) and 11 with df = 2.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9902, 500 points, df = 2 10^U(-2, 5), q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): all 500 fail. For df above 1 and q from 0.001 to 0.5 the errors run from 0.13% (df = 1.5e5) to 47%.
- Gap-map row `scipy.stats.chi2.isf`; not listed there as a match, checked because the crate is already in the build.
- **`ChiSquare::ppf`** itself (checked in part 102): on `gamma_ppf`, read as chi-squared with df = 2a, 381 of 432 points fail; list `CHI2_PPF`. At 10 degrees of freedom and p = 0.95 it gives 13.575389048876506 instead of 18.307038053275143, at 5 and
  p = 0.5 4.777777777777778 instead of 4.351460191095527, and at 1 and p = 1e-300 a negative quantile, -294.27592665551924. Off-grid (scratch scan, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route): seed 10219, 400 points with a normal p: all fail. Gap-map row `scipy.stats.chi2.ppf`.
- Nothing was sent to the crate's authors.
