# 197: cdflib Beta::inverse_ccdf (beta isf) has an absolute error of up to 5e-9 and fails at tiny q

- **Crate / version:** cdflib 0.4.4 (`Beta::new(a, b).inverse_ccdf(q)`)
- **Severity:** high (silently wrong for answers near 0: 7.5e-11 instead of 6.1e-23; an error at tiny q where the answer is 0.0069)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** nearly every input: the error is up to 5e-9 in x itself, so an answer of 0.1 keeps 8 digits, one of 1e-6 keeps 4 and one below 1e-10 none. For q below about 2.2e-162 it returns an error for many shapes with an answer inside (0, 1).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::Beta;
fn main() {
    for (a, b, q) in [(1.0, 1.0, 0.5), (2.0, 10.0, 0.5), (0.5, 1e5, 0.5), (0.5, 0.5, 0.99999), (0.1, 100.0, 0.99), (2.0, 100.0, 1e-20), (1.0, 1e5, 1e-300), (100.0, 100.0, 1e-300)] {
        println!("({a}, {b}, {q:e}) -> {:?}", Beta::new(a, b).inverse_ccdf(q));
    }
}
```

Output:

```text
(1, 1, 5e-1) -> Ok(0.4999999975)
(2, 10, 5e-1) -> Ok(0.1479634261668664)
(0.5, 100000, 5e-1) -> Ok(2.2746375928744076e-6)
(0.5, 0.5, 9.9999e-1) -> Ok(2.0663073796044377e-10)
(0.1, 100, 9.9e-1) -> Ok(7.450580596923835e-11)
(2, 100, 1e-20) -> Ok(0.3919230049199828)
(1, 100000, 1e-300) -> Err(Search(AnswerAboveUpperBound { bound: 1.0 }))
(100, 100, 1e-300) -> Err(Search(AnswerAboveUpperBound { bound: 1.0 }))
```

## Expected

| Input (a, b, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 1, 0.5) | 0.4999999975 | 0.5 | 0.5 |
| (2, 10, 0.5) | 0.1479634261668664 | 0.14796342543060628 | 0.14796342543060637 |
| (0.5, 1e5, 0.5) | 2.2746375928744076e-6 | 2.274685215208846e-6 | 2.274685215208847e-6 |
| (0.5, 0.5, 0.99999) | 2.0663073796044377e-10 | 2.4674011000469455e-10 | 2.4674011000469455e-10 |
| (0.1, 100, 0.99) | 7.450580596923835e-11 | 6.100475223091447e-23 | 6.100475223091466e-23 |
| (1, 1e5, 1e-300) | error "answer above 1" | 0.006883951579066228 | 0.006883951579066228 |
| (100, 100, 1e-300) | error "answer above 1" | 0.9997408496381508 | 0.9997408496381508 |

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. Newton's method on the logarithm of the smaller tail as a function of ln z, which is concave, so that from the first step on every one stays on the same side of the root, where z is the odds x / (1 - x); x and 1 - x both come from the odds, so neither loses digits (`src/tails/beta.rs`). Errors at tiny q are gone with the search. All points of `beta_isf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 5.4e-14).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401 and 13415, the release is wrong at 566 of 576 points of one seed; the fix at none. Speed in finding [086](086-cdflib-fisher-snedecor-inverse-ccdf.md).

## Notes

- Root cause, digits: `src/dist/beta.rs:9-11` (ATOL = 1e-10, TOL = 1e-8). `search_x_y` (`:335`) searches x on [0, 1] for q > 1/2, or 1 - x for q <= 1/2, to 1e-8 relative or 1e-10 absolute; for q <= 1/2 the error of 1 - x passes to x undiminished. The crate documents this for q < 1/2 ("an absolute accuracy of only about 1e-8"). It is CDFLIB's design, faithfully translated.
- Root cause, errors at tiny q: the stepping search hands over to a bracketing root search (`src/search/dzror.rs:228`, CDFLIB's `dzror`), which tests whether two function values have the same sign by `0 <= fc * fb`. The values are of size q at most there, so for q below about 2.2e-162, the square root of the smallest double, the product underflows to 0, the test is true for opposite signs, the bracket is lost and the search ends at a point it had only stepped to (always the same few numbers, such as 1957.4999902125). Confirmed with a scratch copy that compares the signs themselves: all 70 errors on the grid and all 177 in the scan below become answers with the usual accuracy of the search.
- Checklist step 2 (part 99): `_mp_beta_isf` in `reference/rsv_reference/functions.py` (Newton's method on the logarithm of I_{1-x}(b, a), with q itself), tested in `reference/tests/test_functions.py` against the closed forms for a = 1, b = 1 and a = b = 1/2 and against the positive-term series.
- On `beta_isf` 1,006 of 1,127 points fail; lists `BETA_ERROR` (70) and `BETA_SEARCH` (936) in `crates/check-cdflib/src/expected.rs`. The 121 right ones are the ends q = 0 and 1 and answers that the search happens to hit.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance): seed 9904, 500 points, a, b = 10^U(-1, 5), q normal: 10^U(-307.6, -0.3), 10^U(-20, -0.3) and 1 - 10^U(-15, -0.3): 487 fail, 39 of them with an error (largest q 5.2e-162); the largest absolute error of an answer is 5.0e-9. Seed 9903, 300 points with a subnormal q: 177 errors, the other answers off by up to 5.0e-11.
- Gap-map row `scipy.stats.beta.isf`, where cdflib is the other full match. xsf's `betainccinv` is right there for every normal q (finding 135).
- Nothing was sent to the crate's authors.
