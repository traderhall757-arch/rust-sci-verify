# 213: cdflib StudentsT::inverse_ccdf (t isf) has 6 to 10 digits, is wrong for tiny q, and fails above 1e30

- **Crate / version:** cdflib 0.4.4 (`StudentsT::new(df).inverse_ccdf(q)`)
- **Severity:** high (silently wrong: 4.5 times too large at q = 1e-315, 0.1% off next to the median); medium (an error instead of an answer above 1e30); low for the digits lost everywhere else
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** all q. (1) Ordinary q: an absolute error of about 1e-10 and a relative one up to about 1e-8, so 1e-11 to 1e-8 for most answers. (2) q near 1/2, where the answer is near 0: the absolute
  error stays, so 0.1% at an answer of 2.8e-10. (3) q at or below about 1e-300: the search loses its bracket and returns a value far off. (4) True answer above 1e30 (small df and small q): error `AnswerAboveUpperBound`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::StudentsT;
fn main() {
    for (df, q) in [(1.0, 0.05), (4.0, 0.1), (5.0, 1e-10), (2.0, 0.4999999999), (50.0, 1e-315), (3.0, 1e-100), (1.0, 1e-50)] {
        println!("({df}, {q:e}) -> {:?}", StudentsT::new(df).inverse_ccdf(q));
    }
}
```

Output:

```text
(1, 5e-2) -> Ok(6.313751514800938)
(4, 1e-1) -> Ok(1.5332062737131438)
(5, 1e-10) -> Ok(156.82559302546352)
(2, 4.999999999e-1) -> Ok(2.8256938706017835e-10)
(50, 1e-315) -> Ok(60478368.66373798)
(3, 1e-100) -> Err(Search(AnswerAboveUpperBound { bound: 1e30 }))
(1, 1e-50) -> Err(Search(AnswerAboveUpperBound { bound: 1e30 }))
```

## Expected

| Input (df, q) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 0.05) | 6.313751514800938 | 6.313751514675043 | 6.313751514675044 |
| (4, 0.1) | 1.5332062737131438 | 1.5332062740589438 | 1.5332062740589436 |
| (5, 1e-10) | 156.82559302546352 | 156.8255927088943 | 156.82559270889433 |
| (2, 0.4999999999) | 2.8256938706017835e-10 | 2.8284273587713e-10 | 2.8284273587713e-10 |
| (50, 1e-315) | 60478368.66373798 | 13318952.709225897 | 13142644.12650461 (also wrong) |
| (3, 1e-100) | error | 2.225769823822442e33 | 2.225769823822442e33 |
| (1, 1e-50) | error | 3.1830988618379065e49 | 3.1830988618379065e49 |

At (50, 1e-315) SciPy is wrong too. The second route there is `mpmath.betainc(25, 1/2, 0, 50 / (50 + t^2), regularized=True) / 2`: at the true value it equals q to
20 digits, at the crate's value it is 1.4e-33 of q.

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. t^2 is the odds of a beta quantile with a = 1/2, which the routine of finding [197](197-cdflib-beta-inverse-ccdf.md) gives to full precision, next to the median too, and the limit of 1e30 is gone. All points of `t_isf` and `t_ppf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 7.5e-14).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401, 13411 and 13426, the release is wrong at 485 of 733 points of one seed; the fix at none. Speed in finding [086](086-cdflib-fisher-snedecor-inverse-ccdf.md).

## Notes

- Root cause: `src/dist/students_t.rs`, `search_t`: the root search of CDFLIB (`dinvr`/`dzror`) on [-1e30, 1e30] with an absolute tolerance of 1e-10 and a relative one of 1e-8 (the same constants as in findings 086, 196, 197 and 198), so it stops as soon as the bracket is that small, and an answer outside the interval is an error. At q near 1e-300 and below the residuals are so small that their product underflows in `src/search/dzror.rs:228`, which then takes the wrong end of the bracket (finding 086).
- Checklist step 2 (part 102): `_mp_t_isf` in `reference/rsv_reference/functions.py` (the mirrored quantile, with q itself), tested in `reference/tests/test_functions.py` by the round trip through the separate `t_sf` route for q from 5e-324 to 0.9 and against the closed form 1 / tan(pi q) for df = 1.
- On `t_isf` 274 of 475 points fail; lists `T_ISF_BOUND` (58, the error), `T_ISF_TINY` (34, q <= 1e-300) and `T_ISF_SEARCH` (182, the tolerance) in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10201, 400 points, df = 10^U(-1, 6), q normal in both tails and near 1/2: 186 fail, 87 of them by more than 1e-9 and 52 by more than 1e-6. Seed 10202, 150 points with a subnormal q: 125 fail.
- xsf's `stdtri` is right at every one of these points (-stdtri(df, q)).
- `StudentsT::inverse_cdf` uses the same search. It has no dataset check in this crate (lead: 282 of 513 points of `t_ppf` are off in a scratch run).
- Gap-map row `scipy.stats.t.isf`, where cdflib is the other full match.
- Nothing was sent to the crate's authors.
