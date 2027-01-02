# 122: anofox-statistics ptukey and qtukey are far less accurate than documented

- **Crate / version:** anofox-statistics 0.10.1 (`ptukey`, `qtukey`; `tukey_hsd` takes its p-values and confidence limits from them)
- **Severity:** high (silently wrong: with few degrees of freedom a p-value of 0.0014 comes out as 6.5e-7, and the 99% critical value for 20 means and 2 degrees of freedom is 17% too large)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** nearly every q > 0 and 0 < p < 1 with df >= 2 (df < 2 gives NaN, finding 204). How much depends on the input:
  - p-values above 0.001 with q up to 8: at most 1.4e-5 relative for df from 5 to 1,000 and 0.4% for df from 2 to 5;
  - df from 2 to 5 and large q: 14% to all of the value (from about q = 30 for 20 means and 3 degrees of freedom);
  - upper tails below about 1e-10: usually no correct digit (results near 1e-10 where the true value is 1e-17 or 1e-87);
  - df above 25,000: the value for infinitely many degrees of freedom, 1e-5 to 2e-3 off;
  - `qtukey`: for df >= 5, p = 0.95 and 0.99 are right to 3.5e-5, but for 20 means p = 0.1 to 0.2 gives NaN (df = 30 to infinity), and beyond p = 0.999 or below 1e-3 the search often fails: NaN, 0, or 37,338 instead of 10.2.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{ptukey, qtukey};
fn main() {
    // Upper tail P(Q > q) for k means and df error degrees of freedom, 1 range.
    // k = 2 is exact: P(Q > q) = P(|T_df| > q / sqrt 2).
    for (q, k, df) in [
        (1.1547, 2.0, 2.0),
        (3.5, 3.0, 10.0),
        (16.7688, 20.0, 2.0),
        (50.0, 20.0, 3.0),
        (100.0, 20.0, 2.0),
        (302.99, 3.0, 5.0),
        (15.0, 5.0, 100.0),
        (100.0, 2.0, 100.0),
        (4.0, 5.0, 25000.0),
        (4.0, 5.0, 25001.0),
    ] {
        println!("ptukey({q}, {k}, {df}, upper) = {:?}", ptukey(q, k, df, 1.0, false));
    }
    for (p, k, df) in [
        (0.5, 2.0, 2.0),
        (0.95, 3.0, 10.0),
        (0.95, 20.0, 2.0),
        (0.99, 20.0, 2.0),
        (0.1, 20.0, 30.0),
        (0.99999, 10.0, 2.0),
        (1.0 - 1e-10, 3.0, 10.0),
        (1.0 - 1e-10, 20.0, f64::INFINITY),
    ] {
        println!("qtukey({p}, {k}, {df}, lower) = {:?}", qtukey(p, k, df, 1.0, true));
    }
}
```

Output:

```text
ptukey(1.1547, 2, 2, upper) = 0.4999851646467479
ptukey(3.5, 3, 10, upper) = 0.0771033108490472
ptukey(16.7688, 20, 2, upper) = 0.05007938904952547
ptukey(50, 20, 3, upper) = 0.001020433404896659
ptukey(100, 20, 2, upper) = 6.53793967630989e-7
ptukey(302.99, 3, 5, upper) = 5.137385759024227e-7
ptukey(15, 5, 100, upper) = 1.215760825346024e-10
ptukey(100, 2, 100, upper) = 1.215407774424193e-10
ptukey(4, 5, 25000, upper) = 0.037719828813022827
ptukey(4, 5, 25001, upper) = 0.03769606821223903
qtukey(0.5, 2, 2, lower) = 1.1546543213894966
qtukey(0.95, 3, 10, lower) = 3.8767767492891267
qtukey(0.95, 20, 2, lower) = 16.783124160884668
qtukey(0.99, 20, 2, lower) = 44.526266252826744
qtukey(0.1, 20, 30, lower) = NaN
qtukey(0.99999, 10, 2, lower) = 0.0
qtukey(0.9999999999, 3, 10, lower) = 42.71679525542585
qtukey(0.9999999999, 20, inf, lower) = 37337.88918624022
```

## Expected

| Call | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| ptukey(1.1547, 2, 2, upper) | 0.4999851646467479 | 0.5000001748438213 | 0.5000001748438213 |
| ptukey(3.5, 3, 10, upper) | 0.0771033108490472 | 0.07710331083841182 | 0.07710331083841038 |
| ptukey(16.7688, 20, 2, upper) | 0.05007938904952547 | 0.049999930251253294 | 0.0499999302512536 |
| ptukey(50, 20, 3, upper) | 0.001020433404896659 | 0.0006393962198378362 | 0.0006393962198388836 |
| ptukey(100, 20, 2, upper) | 6.53793967630989e-7 | 0.001446872955283089 | 0.0014468729552833404 |
| ptukey(302.99, 3, 5, upper) | 5.137385759024227e-7 | 1.000011302802246e-10 | 1.0000078543015434e-10 |
| ptukey(15, 5, 100, upper) | 1.215760825346024e-10 | 4.647752598036817e-17 | 0.0 |
| ptukey(100, 2, 100, upper) | 1.215407774424193e-10 | 3.3617120379728957e-87 | 0.0 |
| ptukey(4, 5, 25000, upper) | 0.037719828813022827 | 0.03772033668331713 | 0.03772033667520558 |
| ptukey(4, 5, 25001, upper) | 0.03769606821223903 | 0.03772033571255135 | 0.03772033571016631 |
| qtukey(0.5, 2, 2) | 1.1546543213894966 | 1.1547005383792515 | 1.154700538379252 |
| qtukey(0.95, 3, 10) | 3.8767767492891267 | 3.876776750013181 | 3.876776750013158 |
| qtukey(0.95, 20, 2) | 16.783124160884668 | 16.768787951052413 | 16.76878795105245 |
| qtukey(0.99, 20, 2) | 44.526266252826744 | 37.94346228763676 | 37.943462287637324 |
| qtukey(0.1, 20, 30) | NaN | 2.7504518212425513 | 2.7504518212425504 |
| qtukey(0.99999, 10, 2) | 0.0 | 1005.2992359816819 | 1005.2992359645201 |
| qtukey(1 - 1e-10, 3, 10) | 42.71679525542585 | 42.796549329369014 | 42.796491300157534 |
| qtukey(1 - 1e-10, 20, inf) | 37337.88918624022 | 10.20817575342056 | 10.208176059490679 |

For k = 2 the value is also P(|T_df| > q / sqrt 2) in closed form, which gives the first and the eighth row. SciPy's upper tail is 1 - cdf, so it loses the small tails too.

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. `ptukey` takes its double integral by the trapezoidal rule, over the largest value for the range and over ln s for the common scale, which converges faster than any power of the step for such integrands (L. N. Trefethen and J. A. C. Weideman, SIAM Rev. 56 (2014), 385-458). Each tail has an integral of its own. `qtukey` is the secant method for the logarithm of the tail as a function of ln q, which is concave, from a bound of the tail (`src/posthoc/tukey_dist.rs`, new but for the interface). All points of `studentized_range_sf` and `studentized_range_ppf` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 3.7e-14 and 5.3e-15).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, limit 1e-11): seeds 13204 to 13207, 13226, 13231 and 13232, 2 to 40 means, 0.5 to 1e7 and infinitely many degrees of freedom, 1, 2, 3 and 7 ranges: none wrong in the fix (worst 9e-15 where the reference has the digits; its own working precision had to be raised at tails below 1e-30), nearly all in the release. 3,000 levels down to 1e-320 in both tails with 0.03 to 3,000 degrees of freedom (a fixed sequence of random numbers in a scratch program): `ptukey` of `qtukey` gives the level back within 4e-13 for all above 1e-300.

What changes for users: the values differ from R's, on purpose, by what R's are off, so the crate's tests against files of R's values (`ptukey_matches_r`, `qtukey_matches_r`; the files are not in the published crate) need wider limits or new references. A call of `ptukey` takes 0.26 milliseconds, as before, for 10 degrees of freedom and 0.16 instead of 0.05 for 100; `qtukey` 1.2 milliseconds, as before, for 3 means and 1.4 instead of 0.5 for 10; `tukey_hsd` of 3 groups of 10 values 1.4 instead of 1.1.

## Notes

- Root cause: `src/posthoc/tukey_dist.rs` is a port of R's `ptukey.c` (AS 190, Copenhaver and Holland 1988), whose limits it keeps:
  - `ptukey_lower` integrates over the mean square error with 16-point Gauss-Legendre rules on panels of fixed length (`ulen` 1, 0.5, 0.25 or 0.125 by df). For large q the range's distribution rises from 0 to 1 within a small part of the first panel, and for df near 2 the density is not smooth at 0: too few nodes
    see either. From df of about 5,000 on the density is itself narrower than the panel of 0.125.
  - `df > 25000` is treated as infinite (`DLARG`).
  - `ptukey` forms the upper tail as `1 - lower` (documented), and the lower tail's own error, 1e-13 to 1e-3, takes the place of any smaller tail. The documentation promises "about 1e-14 absolute in the lower tail".
  - `wprob`'s 12-point rules give up to 5e-8 absolute even for infinite df (20 means, q = 3.5).
  - `qtukey` runs an unguarded secant iteration on the cdf and stops when two iterates differ by less than `EPS = 0.0001`, "as in R". Where the computed cdf is flat (both tails) a step can land far away, or on the same probability twice, and the next step divides by zero: traced with the crate's own `ptukey` for
    p = 0.1, 20 means and df = 30, the iterates run 1.0, 2.0, 18.3, 3.6, 0, 0.85, 4.6e6, 4.6e5, where the computed cdf is 1 twice.
- Corrected from the draft: errors with few degrees of freedom and large q are far larger than the 2e-5 found then (a true 0.0014 becomes 6.5e-7), and three more causes are named: the switch at df = 25,000, the narrow density below it and `qtukey`'s search, which gives NaN or a number far away.
- Checklist step 2 (part 100): `_mp_studentized_range_sf` and `_mp_studentized_range_ppf` in `reference/rsv_reference/functions.py`, trapezoidal rules for the double integral with a separate integral for each tail, aimed at 25 digits at a precision of 50 and at 50 digits at 100. Tested in
  `reference/tests/test_functions.py` against erfc and Student's t for k = 2, a single integral by adaptive quadrature for k = 3, the closed-form mean range of 5 normals and the printed means for k up to 20, and ten printed critical values.
- On `studentized_range_sf` 564 of 750 points fail here (`PTUKEY` in `crates/check-anofox-statistics/src/expected.rs`), on `studentized_range_ppf` 480 of 630 (`QTUKEY`), 78 of them with NaN.
- A plain double evaluation of the same double integral meets the tolerances at every point of both datasets (tested), so the loss belongs to the method.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, k from {2, 3, 5, 10, 20}, reference the dataset's route at 40 digits, judged with the datasets' tolerances):
  - seed 10001, `ptukey`, 300 points, df = 2 10^U(0, 2.7), q = 10^U(-1, 2): 252 fail. Of the 187 with a true value above 0.001 the worst is 43% off (k = 5, df = 2.26, q = 46.4), of the 85 below 1e-6 every one is wrong.
  - seed 10006, 30 points with df = 10^U(3, 4.39), q uniform in (1, 6): all fail, worst 9.5e-6. Seed 10003, 30 points with df = 10^U(4.4, 6): all fail, 7e-5 in the median, worst 2.0e-3.
  - seed 10002, `qtukey`, 60 points, df = 2 10^U(0, 2.7), p from the middle and both tails: all fail; 2e-9 in the median and at worst 5e-7 for p from 0.01 to 0.99, up to 44% outside, one NaN.
  - part 63d's scans (seed 66): 400 points with k = 2 against the closed form, worst 2.1e-5 absolute.
- Gap-map rows `scipy.stats.studentized_range.ppf` and `scipy.stats.studentized_range.sf`.
- Nothing was sent to the crate's authors.
