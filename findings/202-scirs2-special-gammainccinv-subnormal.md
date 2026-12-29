# 202: scirs2-special gammainccinv and scirs2-stats Gamma::isf are off by up to 2.2e-4 at subnormal q

- **Crate / version:** scirs2-special 0.6.6 (`gammainccinv`) and scirs2-stats 0.6.6 (`Gamma::isf`), without default features; one shared routine
- **Severity:** low (tiny inaccuracy, only for subnormal q; the grading of findings 116 and 150)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** subnormal q up to about 8e-315, where the errors begin at 2e-13; above 1e-9 for q up to 1.2e-318 and above 1e-6 up to 1.7e-321. Every normal q is right. The documentation promises full accuracy down to q = 1e-300.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::Gamma;
fn main() {
    for (a, q) in [(0.5, 5e-324), (100.0, 5e-324), (1e4, 5e-324), (100.0, 1e-315), (100.0, 1e-310)] {
        let x = scirs2_special::gammainccinv(a, q).unwrap();
        let y = Gamma::new(a, 1.0, 0.0).unwrap().isf(q).unwrap();
        println!("({a}, {q:e}) -> {x:?}, {y:?}");
    }
}
```

Output:

```text
(0.5, 5e-324) -> 740.5640009487856, 740.5640009487856
(100, 5e-324) -> 1076.4395898256125, 1076.4395898256125
(10000, 5e-324) -> 14355.931259847275, 14355.931259847275
(100, 1e-315) -> 1055.4930452743051, 1055.4930452743051
(100, 1e-310) -> 1042.7818999519434, 1042.7818999519434
```

## Expected

| Input (a, q) | Crates (the same value) | mpmath (true value) | SciPy |
|---|---|---|---|
| (0.5, 5e-324) | 740.5640009487856 | 740.5633273776781 | 740.4426275781653 (also wrong) |
| (100, 5e-324) | 1076.4395898256125 | 1076.5746549423422 | 1076.5500545077361 (also wrong) |
| (1e4, 5e-324) | 14355.931259847275 | 14354.600345250454 | 14354.77956029844 (also wrong) |
| (100, 1e-315) | 1055.4930452743051 | 1055.4930452739989 | 1055.4687682564088 (also wrong) |
| (100, 1e-310) | 1042.7818999519434 | 1042.7818999519436 | 1042.7818999519436 |

SciPy is wrong at the first four rows, so the second opinion is `mpmath.gammainc(a, x, inf, regularized=True)`: at the true value it equals q to 80 digits.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). For scirs2-stats only: below a tail of 1e-290
`src/incomplete_gamma.rs` adds two steps of Newton's method with the logarithm of the tail, which keeps its digits. Fixed there in full: checked as `scirs2_stats_fix::distributions::gamma::Gamma::isf` and `ppf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 368 points of `gamma_isf` (27 failed) and
all 432 of `gamma_ppf` (6 failed) pass, worst 4.0e-14 (tolerance 2e-13). scirs2-special's `gammainccinv` calls the shared routine directly.

For it, part 131 (2026-12-29) does the same in scirs2-core, in [the scirs2-core patch](../fixes/scirs2-core/0001-Fix-the-gamma-quantiles-of-subnormal-probabilities-a.patch), held too: `standard_quantile` goes on with the two steps where the probability is below 1e-290. Checked as `scirs2_core_fix::numeric::gammainc::gammainccinv` and `gammaincinv`
([reports/scirs2-core-fix-0.1.0.md](../reports/scirs2-core-fix-0.1.0.md)): all 368 points of `gamma_isf` (27 failed) and 432 of `gamma_ppf` (6 failed) pass, worst 4.1e-14.
Off the grid (seed 13109): 719 probabilities from 5e-324 to 1e-280 with shapes from 0.1 to 5,000: the release is wrong at 118, the fix at none (worst 1.2e-13). 1,351,005 other results of the five functions are the same to the last bit. Such a quantile takes 1.9 instead of 1.4 microseconds, others the same.

Off-grid (scratch scan, seed 13022): 500 subnormal probabilities with shapes from 0.1 to 1e4: the release is wrong at 226 (`isf`) and 125 (`ppf`), the fix at none (worst 9.7e-14).

## Notes

- Root cause: `scirs2-core` 0.6.6, `src/numeric/gammainc.rs:1330` (`standard_quantile`): the Newton residual is ln(tail / target) with the tail Q(a, z) as a double, which has few significant bits when it is subnormal. The logarithm of the tail is available without forming it (`ln_gamma_prefix`) and would keep them: a plain double evaluation in the tests does so and meets the tolerance at every subnormal q.
- Checklist step 2 (part 99): `_mp_gamma_isf` and `_mp_chi2_isf` in `reference/rsv_reference/functions.py` (Newton's method on log Q, with q itself), tested in `reference/tests/test_functions.py` against the closed forms for a = 1 and 1/2, the finite sum for whole a, `mpmath.gammainc` and the separate `gamma_sf` route.
- On `gamma_isf` 27 of 352 points with q > 0 fail, 15 at q = 5e-324 and 12 at 1e-315; lists `GAMMAINCCINV` in `crates/check-scirs2-special/src/expected.rs` and `GAMMA_ISF` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9901, 300 points, a = 10^U(-2, 5), q subnormal: 159 fail, worst 2.2e-4. Seed 9902, 500 points, q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): none.
- Gap-map row `scipy.stats.gamma.isf`; not listed there as matches, checked because the crates are already in the build.
- **`Gamma::ppf`** (scirs2-stats; checked in part 102): the same at a subnormal p: on `gamma_ppf` 6 of 432 points fail, all at p = 5e-324; list `GAMMA_PPF`. Shape 1000: 218.1332537448426, where mpmath gives 218.26424714135766 (its forward
  check through `mpmath.gammainc` returns p) and SciPy 218.2643501534942 (also wrong). Off-grid (scratch scan, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route): seed 10219, 400 points with a normal p: none; seed 10220, 150 with a subnormal p: 54, worst 4.4e-5.
- Nothing was sent to the crate's authors.
