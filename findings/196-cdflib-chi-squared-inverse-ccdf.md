# 196: cdflib ChiSquared::inverse_ccdf (chi-squared isf) is 0 for q near 1 and up to 4.8 times too large at tiny q

- **Crate / version:** cdflib 0.4.4 (`ChiSquared::new(df).inverse_ccdf(q)`)
- **Severity:** high (silently wrong: 0 instead of 1.6e-20 at q = 1 - 1e-10, 1957.5 instead of 1427.8 at q = 1e-300)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** every q loses digits (median error 2e-11, up to 1e-7 for q from 1e-150 to 0.5 and answers above 1e-7, by the design of the search). Answers below about 1e-10 are 0 or have no right digit, those near 1e-9 have 2 to 4; for df = 1 that is q above about 0.99999, for df = 0.02 q above 0.5. For q below about 2.2e-162 the answer is off by 0.7% to a factor of 4.8.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::ChiSquared;
fn main() {
    for (df, q) in [(1.0, 0.01), (10.0, 0.05), (1.0, 1.0 - 1e-10), (1.0, 1e-100), (1.0, 1e-161), (1.0, 1e-165), (10.0, 1e-300)] {
        println!("({df}, {q:e}) -> {:?}", ChiSquared::new(df).inverse_ccdf(q));
    }
}
```

Output:

```text
(1, 1e-2) -> Ok(6.634896614141088)
(10, 5e-2) -> Ok(18.30703805330502)
(1, 9.999999999e-1) -> Ok(0.0)
(1, 1e-100) -> Ok(453.9430822386953)
(1, 1e-161) -> Ok(734.5117542337322)
(1, 1e-165) -> Ok(785.6249661500005)
(10, 1e-300) -> Ok(1957.4999902125)
```

## Expected

| Input (df, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 0.01) | 6.634896614141088 | 6.634896601021215 | 6.634896601021217 |
| (1, 1 - 1e-10) | 0 | 1.570796586731449e-20 | 1.570796586731449e-20 |
| (1, 1e-161) | 734.5117542337322 | 734.3790777090973 | 734.3790777090971 |
| (1, 1e-165) | 785.6249661500005 | 752.775083423669 | 752.775083423669 |
| (10, 1e-300) | 1957.4999902125 | 1427.7719561298886 | 1427.7719561298886 |

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. The chi-squared quantile is twice that of a gamma variable of half the degrees of freedom: Newton's method on the logarithm of the smaller tail as a function of ln z, which is concave, so that from the first step on every one stays on the same side of the root (starting bounds of B. Laurent and P. Massart, Ann. Statist. 28 (2000) 1302-1338), and the normal quantile above 1e20 degrees of freedom (`src/tails/gamma.rs`). All points of `chi2_isf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 3.6e-14).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401, 13413 and 13414: the fix is wrong at no point. Speed in finding [086](086-cdflib-fisher-snedecor-inverse-ccdf.md).

## Notes

- Root cause, tiny q: the stepping search hands over to a bracketing root search (`src/search/dzror.rs:228`, CDFLIB's `dzror`), which tests whether two function values have the same sign by `0 <= fc * fb`. The values are of size q at most there, so for q below about 2.2e-162, the square root of the smallest double, the product underflows to 0, the test is true for opposite signs, the bracket is lost and the search ends at a point it had only stepped to (always the same few numbers, such as 1957.4999902125). Confirmed with a scratch copy that compares the signs themselves: at q from 1e-310 to 1e-300 the errors, 3% to 170%, fall to at most 1%, half of them below 2e-9.
- Root cause, the rest: `src/dist/chi_squared.rs:11-13` (ATOL = 1e-10, TOL = 1e-8), the tolerances with which `search_x` (`:262`) accepts x: 1e-8 relative or 1e-10 absolute, so an answer below 1e-10 cannot be resolved. This is CDFLIB's design, faithfully translated; finding 086 is the same for the F distribution. `Gamma::inverse_ccdf` solves the same equation by another method and does not have this error (finding 199).
- Checklist step 2 (part 99): `_mp_gamma_isf` and `_mp_chi2_isf` in `reference/rsv_reference/functions.py` (Newton's method on log Q, with q itself), tested in `reference/tests/test_functions.py` against the closed forms for a = 1 and 1/2, the finite sum for whole a, `mpmath.gammainc` and the separate `gamma_sf` route.
- On `chi2_isf` 265 of 330 points with q > 0 fail; lists `CHI2_TINY` (75) and `CHI2_SEARCH` (190) in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9902, 500 points, df = 2 10^U(-2, 5), q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): 432 fail; 62 of the 63 with q < 1e-161 are off by more than 0.1%, the largest such q being 5.3e-164; 36 answers are 0 where the true value is not. Seed 9901, 300 points with a subnormal q: all fail, all by more than 1e-6.
- Gap-map row `scipy.stats.chi2.isf`, where cdflib is the other full match. xsf's `chdtri` is right there for every normal q (finding 085).
- Nothing was sent to the crate's authors.
