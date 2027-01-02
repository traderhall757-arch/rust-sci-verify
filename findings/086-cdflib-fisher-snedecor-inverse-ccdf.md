# 086: cdflib FisherSnedecor::inverse_ccdf (F isf) is accurate to about 1e-8, returns 0 for q near 1 and wrong values at tiny q

- **Crate / version:** cdflib 0.4.4 (`FisherSnedecor::new(d1, d2).inverse_ccdf(q)`)
- **Severity:** high (silently wrong: 0 instead of 2.5e-20 at q = 1 - 1e-10; 1957.5 instead
  of 466.0 at q = 1e-300)
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft from part 63, 2026-12-11, corrected in part 99: the large errors start at q = 2.2e-162 and have a cause of their own, and an error for an answer above 1e300 is crate wrong)
- **Affected inputs:** nearly every q: relative errors with a median of 6e-12 and up to 1e-8 in the bulk (by design, the search tolerance is 1e-8); 0 or no right digit for answers below about 1e-10, the search's absolute tolerance; errors of 0.03% to a factor of 4.8 for q below about 2.2e-162; an error (`AnswerAboveUpperBound`) for answers between 1e300, the search's upper end, and the largest double.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::FisherSnedecor;
fn main() {
    for (d1, d2, q) in [(1.0, 1.0, 0.5), (30.0, 50.0, 0.05), (1.0, 1.0, 1.0 - 1e-10),
                        (0.5, 4.0, 0.999), (3.0, 1e5, 1e-300), (1e5, 1e5, 1e-300)] {
        println!("({d1}, {d2}, {q:e}) -> {:?}", FisherSnedecor::new(d1, d2).inverse_ccdf(q));
    }
}
```

## Expected

| Input (d1, d2, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 1, 0.5) | 1.0000000000297071 | 1 | 1 |
| (30, 50, 0.05) | 1.6871569338026466 | 1.6871569308783345 | agrees with mpmath |
| (1, 1, 1 - 1e-10) | 0 | 2.4674015085797216e-20 | agrees |
| (0.5, 4, 0.999) | 0 | 3.2768e-12 | agrees |
| (3, 1e5, 1e-300) | 1957.4999902125 | 466.0039644612328 | inf (also wrong) |
| (1e5, 1e5, 1e-300) | 2.4999999749999997 | 1.2644 | inf (also wrong) |

mpmath: x = (d2/d1) e^-s with s = `_mp_betaincinv_logit(d2/2, d1/2, q)` (the route of the
`betaincinv` and `f_ppf` datasets), forward-checked: sf(466.0039644612328; 3, 1e5) =
1.00000000000001e-300, while sf(1957.4999902125) = 4.1e-1238.

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. The quantile comes from the odds x / (1 - x) of a beta quantile: Newton's method on the logarithm of the smaller tail as a function of ln z, which is concave, so that from the first step on every one stays on the same side of the root. Both tails are tested, the smaller one is solved for, and for a parameter above 1e40 the odds are a gamma quantile over that parameter (`src/tails/beta.rs`). All points of `f_isf` and `f_ppf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 1.4e-13). `dzror` compares the signs themselves now, for the functions that still use the search.

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401, 13416 and 13425, the release is wrong at 993 of 1,202 upper quantiles of one seed; the fix at none of any.

The final version of the patch, all its functions: seeds 13461 to 13472 and, for small shapes, 13651 to 13653: 194,167 cases, the release wrong or without an answer at about 52,000. The fix is beyond the limit at 5: an F tail of 6.8e-135 (off by 2.4e-12, where one rounding error of x moves it by 1.1e-12), three beta quantiles that are 1 to the last digits of a double, and a t quantile for 1.6e-4 degrees of freedom (5.4e-12: for a small shape the accuracy is about 1e-15 over the shape). Shapes up to 1.8e308, where every tail is 0 or 1, are right at 23,158 of 23,180 points; the other 22 are NaN as in the release, because the sum of the parameters overflows. After the last small edits: seeds 13481 and 13483, 21,441 cases, none wrong.

What changes for users: A quantile takes 2.6 instead of 1.7 microseconds (beta 2.5 and 1.4, chi-squared 1.06 and 0.64, gamma 1.07 and 0.24, t 2.9 and 1.3, binomial 5.6 and 2.5, normal 0.2 and 0.1); for parameters 10,000 times larger beta takes 29 instead of 4.4, gamma 15 instead of 0.15 and the binomial 160 instead of 5.1. The lower quantiles are finding [336](336-cdflib-inverse-cdf.md).

## Notes

- Root cause, most errors: `src/dist/fisher_snedecor.rs:9-11` (ATOL = 1e-10, TOL = 1e-8) and the
  `dstinv`/`dinvr` search at `:347-351`: a relative tolerance of 1e-8 on x and an absolute
  tolerance on cum - p, which accepts x = 0 where the answer is below ATOL. This is CDFLIB's design, faithfully translated.
- Root cause, tiny q (part 99): the stepping search hands over to a bracketing root search (`src/search/dzror.rs:228`),
  which tests whether two function values have the same sign by `0 <= fc * fb`. For q below about 2.2e-162, the square
  root of the smallest double, the product underflows to 0, the bracket is lost, and the search ends at a point it had only
  stepped to (1957.4999902125 again and again). Confirmed with a scratch copy that compares the signs themselves: the errors at
  q from 1e-310 to 1e-300 fall to at most 0.2% on the dataset (in the second scan below: median 1e-9, worst 3%). Findings 196 to 198 share this cause.
- Off-grid, part 63 (scratch scan, `default_rng(63)`): d1, d2 = 10^U(-1, 6), q = 10^U(-300, 0) or
  1 - 10^U(-15, -0.3), 80 points: 64 errors above 1e-13, 30 above 1e-6 (5 of them an
  error where the answer overflows, which the conventions accept); median 6.9e-10.
- Gap-map row `scipy.stats.f.isf`.
- Checklist step 2 (part 99): `_mp_f_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`
  against the closed forms for d1 = 2, d2 = 2 and d1 = d2 = 1, the separate `f_sf` route and the reciprocal of `f_ppf`.
- On `f_isf` 677 of 1,127 points fail; lists `F_TINY` (140), `F_RANGE` (12) and `F_SEARCH` (525) in
  `crates/check-cdflib/src/expected.rs`.
- Off-grid, part 99 (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9905, 500 points, d1, d2 = 10^U(-0.3, 5), q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): 378 fail. Seed 9906, 300 points,
  q = 10^U(-307.6, -100): 263 fail. All 265 points of both with q < 2.2e-162 and an answer below 1e300 are off by more than 0.02%.
- A right way to the F isf with crates checked here: 1 / `xsf::fdtri(d2, d1, q)`, because 1/X has the F(d2, d1) distribution. In
  the same scans it fails 1 of 800 points (2.9e-13 off); on the dataset it is off at subnormal q, as findings 085, 116 and 135,
  4.6e-12 off at one point with q = 2^-1022, and 2.0e-13 to 4.7e-13 off at six with d1 = 1e5 and q from 0.9 to 0.99999.
- Nothing was sent to the crate's authors.
