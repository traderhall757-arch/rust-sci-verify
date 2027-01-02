# 218: cdflib Normal::inverse_ccdf (norm isf) loses digits near q = 1/2 and at subnormal q

- **Crate / version:** cdflib 0.4.4 (`Normal::inverse_ccdf(q)`)
- **Severity:** low (an absolute error below 1e-16, which is a relative one of up to 14% where the answer is near 0; 1.1e-5 at subnormal q)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** q within about 1e-4 of 1/2, where the answer is near 0, and subnormal q. Right elsewhere.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::Normal;
fn main() {
    let n = Normal::new(0.0, 1.0);
    for q in [0.05, 0.4999, 0.4999999999, 0.499999999999999, 0.5, 1e-310, 5e-324] {
        println!("inverse_ccdf({q:e}) = {:?}", n.inverse_ccdf(q).unwrap());
    }
}
```

Output:

```text
inverse_ccdf(5e-2) = 1.6448536269514729
inverse_ccdf(4.999e-1) = 0.0002506628300879989
inverse_ccdf(4.999999999e-1) = 2.506628136979324e-10
inverse_ccdf(4.99999999999999e-1) = 2.4590095386891733e-15
inverse_ccdf(5e-1) = 6.637989916170446e-17
inverse_ccdf(1e-310) = 37.662656306941685
inverse_ccdf(5e-324) = 38.46697905909965
```

## Expected

| q | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 0.05 | 1.6448536269514729 | 1.6448536269514726 | 1.6448536269514729 |
| 0.4999 | 0.0002506628300879989 | 0.00025066283008800747 | 0.0002506628300880075 |
| 0.4999999999 | 2.506628136979324e-10 | 2.506628482030354e-10 | 2.506628482030354e-10 |
| 0.499999999999999 | 2.4590095386891733e-15 | 2.50462478220459e-15 | 2.5046247822045905e-15 |
| 0.5 | 6.637989916170446e-17 | 0 | 0 |
| 1e-310 | 37.662656306941685 | 37.663060331949524 | 37.663060331949524 |
| 5e-324 | 38.46697905909965 | 38.467405617144344 | 38.467405617144344 |

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. Next to 1/2 and for a subnormal q, x^2 / 2 is the quantile of a gamma variable with shape 1/2 (`src/tails/gamma.rs`); elsewhere CDFLIB's value stays, which is right. All points of `norm_isf` and `norm_ppf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 7.1e-16).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401 and 13412, the release is wrong at 19,896 of 36,774 points of one seed, most of them next to 1/2; the fix at none. Speed in finding [086](086-cdflib-fisher-snedecor-inverse-ccdf.md).

## Notes

- Root cause: `src/special/normal.rs:227`, `dinvnr`: Newton steps on `cumnor(x) - p`. Near the median the difference of two numbers near 1/2 has an absolute error of 1e-16, so the answer has too. At subnormal q `cumnor` returns 0 (finding 217), so the starting value is returned unrefined; the comment there says so.
- Checklist step 2 (part 102): `_mp_norm_isf` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` by the round trip through the separate `norm_sf` and `norm_cdf` routes for q from 5e-324 to 1 - 1e-16.
- On `norm_isf` 9 of 138 points fail, two at a subnormal q and seven within 1e-5 of 1/2; list `NORMAL_ISF` in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10213, 600 points with a normal q away from 1/2: none. Seed 10214, 300 points near 1/2: 234 fail, worst 14%. Seed 10215, 200 points with a subnormal q: all fail, by about 1.1e-5.
- xsf (`-ndtri(q)`) and scirs2-stats (`Normal::isf`) are right at every one of these points.
- Gap-map row `scipy.stats.norm.isf`, where cdflib is the other full match.
- Nothing was sent to the crate's authors.
