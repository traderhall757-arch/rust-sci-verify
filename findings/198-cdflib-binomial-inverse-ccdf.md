# 198: cdflib Binomial::inverse_ccdf fails for n < 5 and p = 0 and is far off at tiny q

- **Crate / version:** cdflib 0.4.4 (`Binomial::new(n, p).inverse_ccdf(q)`)
- **Severity:** high (silently wrong for q below about 1e-162: 395 instead of 163); medium for n < 5 (an error for every q > 0)
  **Kept high in part 124** (2026-12-26): q = 1, an ordinary number, gives 5 where the smallest count is 0, without an error ([README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** n from 1 to 4: an error for every q above 0. p = 0: an error for 0 < q < 1 (the answer is 0). q below about 2.2e-162: most answers wrong, by up to the whole range. n about 1e8: off by 1 at some ordinary q, because the search stops at 1e-8 relative. q = 1: 5, where the smallest count is 0.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::Binomial;
fn main() {
    for (n, p, q) in [(20, 0.5, 0.05), (4, 0.5, 0.05), (20, 0.0, 0.05), (1000, 0.001, 1e-100), (1000, 0.001, 1e-300), (100_000_000, 0.5, 0.99), (100_000_000, 0.9, 0.001), (1000, 0.9, 1.0)] {
        println!("({n}, {p}, {q:e}) -> {:?}", Binomial::new(n, p).inverse_ccdf(q));
    }
}
```

Output:

```text
(20, 0.5, 5e-2) -> Ok(13.152282256714699)
(4, 0.5, 5e-2) -> Err(Search(StartOutOfRange { start: 5.0, small: 0.0, big: 4.0 }))
(20, 0, 5e-2) -> Err(Search(AnswerAboveUpperBound { bound: 20.0 }))
(1000, 0.001, 1e-100) -> Ok(68.17353163795585)
(1000, 0.001, 1e-300) -> Ok(394.999998025)
(100000000, 0.5, 9.9e-1) -> Ok(49988368.00046735)
(100000000, 0.9, 1e-3) -> Ok(90009268.9874891)
(1000, 0.9, 1e0) -> Ok(5.0)
```

## Expected

| Input (n, p, q) | Crate | Crate, rounded up | mpmath (true value) | SciPy |
|---|---|---|---|---|
| (20, 0.5, 0.05) | 13.152282256714699 | 14 | 14 | 14 |
| (4, 0.5, 0.05) | error "start 5 outside [0, 4]" |  | 4 | 4 |
| (20, 0, 0.05) | error "answer above 20" |  | 0 | 0 |
| (1000, 0.001, 1e-300) | 394.999998025 | 395 | 163 | 1000 (also wrong) |
| (1e8, 0.5, 0.99) | 49988368.00046735 | 49988369 | 49988368 | 49988368 |
| (1e8, 0.9, 0.001) | 90009268.9874891 | 90009269 | 90009270 | 90009270 |
| (1000, 0.9, 1) | 5 | 5 | 0 | -1 (its convention) |

The crate documents another quantity than SciPy: the real number s in [0, n] with S(s) = q on the continuous extension of the survival function. S decreases, so SciPy's answer, the smallest whole k with S(k) <= q, is s rounded up, and 0 where the crate says that the answer is below 0. The check applies that rule, so the other definition alone never counts as an error. At (1000, 0.001, 1e-300) mpmath gives S(162) = 1.8e-298 and S(163) = 9.4e-301.

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. The whole count is found by bisection, and the real one between two counts, as CDFLIB defines it, by false position (M. Dowell and P. Jarratt, BIT 11 (1971) 168-174), on logarithms of the tail (`src/tails/count.rs`). q = 1 gives 0, and n below 5 works. All points of `binom_isf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md)).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seed 13417, the release is wrong at 1,589 of 5,750 points; the fix at none. Speed in finding [086](086-cdflib-fisher-snedecor-inverse-ccdf.md).

## Notes

- Root cause, small n: `src/dist/binomial.rs:361` starts the search at s = 5 whatever n is; CDFLIB's search refuses a start outside [0, n]. The crate documents it.
- Root cause, p = 0: S(s) is 0 everywhere, so the search for S(s) = q walks past n.
- Root cause, tiny q: the stepping search hands over to a bracketing root search (`src/search/dzror.rs:228`, CDFLIB's `dzror`), which tests whether two function values have the same sign by `0 <= fc * fb`. The values are of size q at most there, so for q below about 2.2e-162, the square root of the smallest double, the product underflows to 0, the test is true for opposite signs, the bracket is lost and the search ends at a point it had only stepped to (always the same few numbers, such as 1957.4999902125). Confirmed with a scratch copy that compares the signs themselves: with it, all 500 points of the scan below are right.
- Root cause, large n: TOL = 1e-8 relative is a distance of 1 at s = 1e8.
- Checklist step 2 (part 99): `_mp_binom_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the definition in exact fractions at every grid point with n <= 1000 and against the cdf and sf routes for larger n.
- On `binom_isf` 509 of 1,277 points fail; lists `BINOM_START` (348), `BINOM_NO_MASS` (75), `BINOM_TINY` (66) and `BINOM_SEARCH` (20: 17 at q = 1, 3 at n = 1e8) in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9907, 500 points, n = 10^U(0.7, 8), p = U(0, 1) or 10^U(-8, -1), q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): 52 fail, all of them among the 76 with q < 1e-161 (largest failing q 1.9e-166), by up to the whole range (690513 instead of 245875).
- Correction to the spot check of part 63 ("pass"): it had no q below 1e-100 and no n below 5.
- Gap-map row `scipy.stats.binom.isf`. No other crate in this repository has a binomial isf. SciPy's own is wrong for q <= 1e-20 (it inverts the cdf at the rounded 1 - q).
- Nothing was sent to the crate's authors.
