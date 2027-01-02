# 215: cdflib StudentsT::cdf and ccdf return 0 when the square of t overflows

- **Crate / version:** cdflib 0.4.4 (`StudentsT::cdf`, `StudentsT::ccdf`)
- **Severity:** medium (silently wrong: 0 instead of 4e-31), but only for |t| above 1.34e154
  Was high until part 124 (2026-12-26): |t| above 1.34e154 is needed. 17,000 values of |t| from 1e6 to 1e150 with df from 0.01 to 10 (part 124) are right to 2e-11 (rule in [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** |t| above about 1.34e154 with df small enough that the tail is not 0 there: below about 2.1. Right for every smaller |t|.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::StudentsT;
use cdflib::traits::ContinuousCdf;
fn main() {
    for (df, t) in [(1.0, -1e154), (1.0, -1e155), (0.5, -1e300), (0.1, -1e300)] {
        println!("StudentsT({df}).cdf({t:e}) = {:e}", StudentsT::new(df).cdf(t));
    }
}
```

Output:

```text
StudentsT(1).cdf(-1e154) = 3.1830988618379063e-155
StudentsT(1).cdf(-1e155) = 0e0
StudentsT(0.5).cdf(-1e300) = 0e0
StudentsT(0.1).cdf(-1e300) = 0e0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| df = 1, t = -1e154 | 3.1830988618379063e-155 | 3.1830988618379068e-155 | 3.1830988618379068e-155 |
| df = 1, t = -1e155 | 0 | 3.1830988618379066e-156 | 0 (also wrong) |
| df = 0.5, t = -1e300 | 0 | 3.207009754142229e-151 | 0 (also wrong) |
| df = 0.1, t = -1e300 | 0 | 4.1738031371732015e-31 | 0 (also wrong) |

SciPy is wrong in the same way. The second route is the leading term of the tail, Gamma((df + 1) / 2) / (sqrt(pi) Gamma(df / 2)) df^(df / 2 - 1) |t|^-df, whose relative error is of the order df^2 / t^2: it gives
the same doubles. For df = 1 it is 1 / (pi |t|).

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. Where t^2 overflows, the tail is the first term of its series, from ln t (`beta_tail_near_zero` in `src/tails/beta.rs`). All points of `t_cdf` and `t_sf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 9.8e-14).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401, 13411 and 13426, the release is wrong at 8 of 255 points of one seed; the fix at none. Ordinary tails are as fast as before.

## Notes

- Root cause: `src/dist/students_t.rs:92`, `cumt`: `xx = df / (df + pow2(t))`. `pow2(t)` is infinite above sqrt(1.8e308) = 1.34e154, so xx is 0 and so is the tail. (df / t) / t would keep it.
- Checklist step 2: `_mp_t_cdf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the closed forms for df = 1, 2 and 3, the hypergeometric series and, deep in the tails, the beta series.
- On `t_cdf` and on `t_sf` 3 of 1,007 points fail each, all at |t| = 1e300; lists `T_CDF` and `T_CCDF` in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10207, 300 points, |t| from 1e120 to 1e308 and df from 0.01 to 3.2: 206 fail, every one with |t| of 1.48e155 or more. Seed 10208, 500 points with ordinary t: none. xsf's `stdtr` is right at all 800.
- Gap-map rows `scipy.stats.t.cdf` and `scipy.stats.t.sf`; cdflib is not listed there as a match, checked because the crate is already in the build.
- Nothing was sent to the crate's authors.
