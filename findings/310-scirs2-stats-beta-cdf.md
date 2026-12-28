# 310: scirs2-stats Beta::sf is 1 for small x whatever the shapes are, and cdf and sf lose digits for large shapes

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::Beta::cdf` and `sf`; without default features)
- **Severity:** high (silently wrong: `sf` is 1 instead of 0.974 at a = 0.1, b = 10000, x = 1e-20); for `cdf`, and for x that are not small, only an inaccuracy of at most 2e-10
- **Status:** approved (Claude, checklist complete, 2026-12-27)
- **Affected inputs:** (1) `sf` with a well below 1 and small x: the error is that of x^a / (a B(a, b)) if x is off by 1e-16, so all of the lower tail is missing for x below 1e-16. (2) Both, with a or b from about 100 up: 1e-12 to 2e-10 off for shapes up to 1e4.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::Beta;
use scirs2_stats::traits::ContinuousCDF;
fn main() {
    for (a, b, x) in [(0.1, 1e4, 1e-20), (0.1, 1e4, 1e-10), (1e4, 1e4, 0.5), (1e4, 0.1, 0.9999)] {
        let d = Beta::new(a, b, 0.0, 1.0).unwrap();
        println!("a = {a:?}, b = {b:?}, x = {x:?}: cdf {:?}, sf {:?}", d.cdf(x), ContinuousCDF::sf(&d, x));
    }
}
```

Output:

```text
a = 0.1, b = 10000.0, x = 1e-20: cdf 0.02640324901671949, sf 1.0
a = 0.1, b = 10000.0, x = 1e-10: cdf 0.26403246616662596, sf 0.7359675316515895
a = 10000.0, b = 10000.0, x = 0.5: cdf 0.5000000000006778, sf 0.5000000000286743
a = 10000.0, b = 0.1, x = 0.9999: cdf 0.02412715030558632, sf 0.9758728496802129
```

## Expected

| a, b, x | Crate (cdf, sf) | mpmath (true value) | SciPy `beta.cdf`, `beta.sf` |
|---|---|---|---|
| 0.1, 1e4, 1e-20 | 0.02640324901671949, 1 | 0.026403249016625673, 0.97359675098337433 | 0.026403249016625687, 0.9735967509833743 |
| 0.1, 1e4, 1e-10 | 0.26403246616662596, 0.7359675316515895 | 0.26403246616570971, 0.73596753383429029 | 0.2640324661657098, 0.7359675338342903 |
| 1e4, 1e4, 0.5 | 0.5000000000006778, 0.5000000000286743 | 0.5, 0.5 | 0.4999999999999989, 0.5 |
| 1e4, 0.1, 0.9999 | 0.02412715030558632, 0.9758728496802129 | 0.024127150309053509, 0.97587284969094649 | 0.024127150309053495, 0.9758728496909465 |

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). `src/incomplete_beta.rs` computes both tails from x and 1 - x: the smaller one from
the continued fraction DLMF 8.17.22, or, where that converges slowly or cancels, from the integral by the trapezoidal rule after a double-exponential change of variables. The factor in front is that of [finding 167](167-scirs2-stats-beta-pdf.md). Fixed in full: checked as
`scirs2_stats_fix::distributions::beta::Beta::cdf` and `sf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 1,895 points of `beta_cdf` (153 failed) and of `beta_sf` (224 failed) pass, worst 4.7e-14 (tolerance 5e-13).
A call takes 2 to 6 times as long: 0.4 microseconds for small shapes, 8 for shapes of 3,000 and 5,000 near the mean.

Off-grid (scratch scan, seed 13022): 499 points with shapes from 0.01 to 1e5: the release is wrong at 115 (`cdf`) and 118 (`sf`), the fix at none (worst 5.2e-14).

## Notes

- Root causes: (1) `src/distributions/beta.rs`, `sf`, passes 1 - x to statrs's `beta_reg(b, a, 1 - x)`, which rounds x away. (2) `regularized_incomplete_beta` (line 481) and statrs form the factor x^a (1 - x)^b / B(a, b) as the exponential of a difference of
  logarithms that grow with the shapes. `cdf` also returns 0.5 for any point within 1e-10 of a = b = 2, x = 0.5 ("Handle special cases for tests").
- Checklist step 2: the datasets `beta_cdf` and `beta_sf` exist already and are tested in `reference/tests/test_functions.py`; the two tails here also from the series of 2F1 with 60 digits.
- Lists `BETA_CDF` (153 points, worst 1.6e-10) and `BETA_SF` (224 points; 18 above 1e-9, 9 above 1e-6) in `crates/check-scirs2-stats/src/expected.rs`.
- `StudentT` and `ChiSquare` have tails of their own ([302](302-scirs2-stats-student-t-cdf.md), [306](306-scirs2-stats-chi-square-sf.md)). The F distribution and several private copies in the crate use the same kind of formula.
- **Use instead:** `1 - cdf(x)` for small x; statrs's `Beta` with its held patch.
- Gap-map rows `scipy.stats.beta.cdf` and `beta.sf`: no change, scirs2-stats scores neither.
- Nothing was sent to the crate's authors.
