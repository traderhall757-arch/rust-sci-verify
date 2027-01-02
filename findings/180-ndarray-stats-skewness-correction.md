# 180: ndarray-stats corrects the rounded mean with the wrong binomial coefficients, so skewness loses digits far from 0

- **Crate / version:** ndarray-stats 0.7.0 (`SummaryStatisticsExt::skewness`; the shared `central_moments` is used by `kurtosis` and `central_moment` too)
- **Severity:** high (silent: a relative error of 1e-8 at 1e8, above 1e-6 from about 1e10 and 1e-4 at 1e12 times the spread)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** data far from 0 compared with their spread. The error is a third of the one that leaving the correction out
  would give, with the opposite sign: about 2e-12 at 1e4, 2e-8 at 1e8, 1e-4 at 1e12.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add ndarray-stats@=0.7.0 ndarray@=0.17.2
use ndarray::array;
use ndarray_stats::SummaryStatisticsExt;
fn main() {
    let v = array![0.0, 0.25, 0.5, 1.0, 4.0]; // g1 = 1.3174202147343306 at every offset
    for a in [0.0, 1e4, 1e8, 1e12] {
        println!("plus {a:e}: {:?}", (&v + a).skewness().unwrap());
    }
}
```

Output:

```text
plus 0e0: 1.3174202147343308
plus 1e4: 1.3174202147340823
plus 1e8: 1.3174202188088207
plus 1e12: 1.3174369032934705
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `skew` |
|---|---|---|---|
| [0, 1/4, 1/2, 1, 4] | 1.3174202147343308 | 1.3174202147343306 | 1.3174202147343312 |
| the same + 1e8 | 1.3174202188088207 | 1.3174202147343306 | 1.3174202025108621 |
| the same + 1e12 | 1.3174369032934705 | 1.3174202147343306 | 1.317370146855303 |

The sample's doubles are exact at every offset, so g1 is the same. The second route is the plain double evaluation of
the dataset's tests, which corrects the deviations by their own mean and is right at every offset.

## Notes

- Root cause: `src/summary_statistics/means.rs:311-320`, `central_moment_coefficients`. With the deviations d from the
  rounded mean and their moments m_k, the third central moment is m3 + 3 m2 c + 3 m1 c^2 + c^3 with
  c = -m1. The code takes the binomial row of `moments.len()`, which is one more than the order: 1, 4, 6, 4
  instead of 1, 3, 3, 1. So the first-order term is over-corrected by a third. `IterBinomial::new(order - 1)`
  gives the intended row: for the sample above + 1e8 it returns 1.317420214734331 (computed in Python with both
  rows; the wrong one reproduces the crate's 1.3174202188088207).
- Checklist step 2 (part 97): `_mp_skew` in `reference/rsv_reference/functions.py` (exact rational
  central moments), tested in `reference/tests/test_functions.py` against the raw power sums, a value
  worked out by hand, invariance under scaling, and a plain double evaluation (scaled sample, deviations
  corrected by their own mean) that stays inside the tolerance at every scale and offset.
- On `skew_offset` 28 of 60 points fail, 12 of 20 at loc = 1e4 and 16 at 1e8, by 2.4e-13 to 6.8e-7, none at
  loc = 10; list `SKEW_OFFSET` in `crates/check-ndarray-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9707, 900 exponential samples of n = 4 to 40 moved by 10^U(0, 15): 676 fail, from 110 on; the worst error by
  offset is 1.4e-11 (up to 1e4), 3.5e-8 (up to 1e8) and 3.0e-3 (up to 1e12), a third of SciPy's in each range.
- **`kurtosis`** (checked in part 102) has the same fault: on `kurtosis_offset` 30 of 60 points fail, at loc 1e4 and 1e8; list `KURTOSIS_OFFSET`. For 0, 1/4, 1/2, 1, 4, 8 the kurtosis is 2.7296023910444154 at every offset;
  the crate gives 2.729602392997473 with 1e8 added (7e-10 off) and 2.729586390703203 with 1e12 (6e-6 off), SciPy 2.729602383232182 and 2.7296663889591977. The route `_mp_kurtosis` is tested against raw power sums, a hand calculation and a plain double evaluation.
  Off-grid (scratch scan, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route): seed 10228, 900 exponential samples moved by 10^U(0, 15): 654 fail. `central_moment` was not checked.
- Gap-map row `scipy.stats.skew`, where ndarray-stats is another full match.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the ndarray-stats patch](../fixes/ndarray-stats/0001-Fix-the-skewness-kurtosis-and-geometric-mean-of-ndar.patch), held, not submitted (rule 8).
`central_moment_coefficients` takes the binomial coefficients of the order asked for; it took those of one order higher, so the correction for the rounded mean was wrong. And the sums keep their rounding errors (A. Neumaier, Z. Angew. Math. Mech. 54 (1974) 39-51). Fixed in full: checked as
`ndarray_stats_fix::SummaryStatisticsExt::skewness`, `kurtosis` and `central_moments` ([reports/ndarray-stats-fix-0.1.0.md](../reports/ndarray-stats-fix-0.1.0.md)), all points of `skew_offset` and `kurtosis_offset` pass (58 failed), worst 9.8e-16. `central_moment` and `central_moments`, not checked before, had the same fault.

Off-grid (scratch scan, numpy `default_rng(13403)`, reference exact rational moments in mpmath): 1,200 samples, of ordinary size, far from 0, very large or small, both, constant and nearly constant, and some of 1e6 values. The patched crate is never wrong, worst 2e-15, and 1.3e-13 for the fifth and sixth
moment of nearly constant data. `skewness` takes 1.1 times as long for 10 values and 2.6 times for 1,000.
