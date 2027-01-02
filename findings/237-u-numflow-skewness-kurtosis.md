# 237: u-numflow skewness_moment and kurtosis_moment lose digits far from 0, give NaN at extreme sizes and a number for constant data

- **Crate / version:** u-numflow 0.17.0 (`stats::skewness_moment`, `stats::kurtosis_moment`, and the adjusted `stats::skewness` and `stats::kurtosis`)
- **Severity:** high (silently wrong: 1 or -1 for some constant data, which have no skewness, and digits lost far from 0); medium at extreme sizes (NaN or None)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Data far from 0 compared with their spread: about 1e-12 off at 1e4 times, 1e-8 at 1e8 times and 1e-4 at 1e12 times, as SciPy. (2) Constant data whose rounded mean differs from the
  constant (0.1 six times; about 1 in 8 constants with two decimals): skewness -1 or 1, excess kurtosis -2. Other constant data give `None`, as they should. (3) Data with a spread below about 1e-103 or above 1e102 (skewness), 1e-77 or 1e76 (kurtosis): NaN, or
  `None` below about 1e-162.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add u-numflow@=0.17.0
use u_numflow::stats::{kurtosis_moment, skewness_moment};
fn main() {
    let v = [0.0, 0.25, 0.5, 1.0, 4.0]; // skewness 1.3174202147343306 at every offset and size
    for a in [0.0, 1e4, 1e8, 1e12] {
        let x = v.map(|t| t + a);
        println!("plus {a:e}: {:?} {:?}", skewness_moment(&x), kurtosis_moment(&x));
    }
    for s in [1e-200, 1e-120, 1e-90, 1e90, 1e120] {
        let x = v.map(|t| t * s);
        println!("times {s:e}: {:?} {:?}", skewness_moment(&x), kurtosis_moment(&x));
    }
    println!("0.1 six times: {:?} {:?}", skewness_moment(&[0.1; 6]), kurtosis_moment(&[0.1; 6]));
    println!("0.1 three times: {:?}", skewness_moment(&[0.1; 3]));
}
```

Output:

```text
plus 0e0: Some(1.3174202147343312) Some(-0.0058902524237911535)
plus 1e4: Some(1.317420214735077) Some(-0.00589025242248109)
plus 1e8: Some(1.317420202510862) Some(-0.005890273895051923)
plus 1e12: Some(1.317370146855303) Some(-0.00597819870159233)
times 1e-200: None None
times 1e-120: Some(NaN) Some(NaN)
times 1e-90: Some(1.3174202147343308) Some(NaN)
times 1e90: Some(1.3174202147343304) Some(NaN)
times 1e120: Some(NaN) Some(NaN)
0.1 six times: Some(-1.0) Some(-2.0)
0.1 three times: Some(-1.0)
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `skew`, `kurtosis` |
|---|---|---|---|
| [0, 1/4, 1/2, 1, 4], skewness | 1.3174202147343312 | 1.3174202147343306 | 1.3174202147343312 |
| the same + 1e8 | 1.317420202510862 | 1.3174202147343306 | 1.3174202025108621 |
| the same + 1e12 | 1.317370146855303 | 1.3174202147343306 | 1.317370146855303 |
| [0, 1/4, 1/2, 1, 4], excess kurtosis | -0.0058902524237911535 | -0.0058902524237924710 | -0.0058902524237911535 |
| the same + 1e12 | -0.00597819870159233 | -0.0058902524237924710 | -0.00597819870159233 |
| 0.1 six times | -1 and -2 | undefined (0 / 0) | NaN |

The sample's doubles are exact at every offset, so both numbers are the same there. Where SciPy is wrong too, the second route is the plain double evaluation of the datasets' tests, which corrects the
deviations by their own mean and is right at every offset and size.

## Notes

- Root cause: `central_moments` (`src/stats.rs:497-522`) takes deviations from the rounded mean (`let d = x - mean`, line 510) and does not correct them; the compensated sum for the mean does not help, because the mean itself is no double. Its squares, cubes and fourth powers under- and overflow, and the test for
  constant data, `m2 == 0.0` (line 517), misses those whose rounded mean differs from the constant.
- Judged by the settled answers 6 (a made-up result for constant data is high) and 7 (data far from 0 strictly) of 2026-12-24. The same faults: findings 179 (scirs2-stats), 180 and 181 (ndarray-stats), 102 (statrs) and SciPy itself.
- Checklist step 2 (parts 97 and 102): `_mp_skew` and `_mp_kurtosis` in `reference/rsv_reference/functions.py` (exact rational central moments), tested in `reference/tests/test_functions.py` against raw power sums, values worked out
  by hand and a plain double evaluation. The crate fails 11 points of `skew` (10 extreme sizes, 1 constant), 30 of 60 of `skew_offset`, 11 of `kurtosis` and 29 of 60 of `kurtosis_offset`; lists in `crates/check-u-numflow/src/expected.rs`. The check adds the 3 that `kurtosis_moment` takes off.
- Off-grid (scratch scans, not committed, rule 6; numpy `default_rng(seed)`, reference the datasets' mpmath routes, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 10912, 900 exponential samples of 5 to 40 values moved by
  10^U(0, 15): 691 wrong for the skewness and 672 for the kurtosis; the worst error of the skewness is 4e-12 up to 1e4, 8e-8 up to 1e8 and 6e-3 up to 1e12. Seed 10913, 1,000 constants with two decimals between 0 and 10: 109 give 1 or -1 when repeated 6 times, 142 when repeated 10 times.
- The adjusted `skewness` and `kurtosis` (SciPy's `bias=False`), not checked at first, have the same fault at the same points (part 134, "Fix").
- Gap-map rows `scipy.stats.skew` and `scipy.stats.kurtosis`, where u-numflow is another full match.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the u-numflow patch](../fixes/u-numflow/0001-Fix-skewness-kurtosis-and-the-Box-Cox-transform-for-.patch), held, not submitted (rule 8).
All four functions, the moment coefficients and the adjusted `skewness` and `kurtosis`, share one calculation of the central moments: the data in units of a power of two near their size, deviations from the mean, those deviations less their own mean, and again a unit of their size. Constant data are recognized by comparing the values and give `None`.
Fixed in full: checked as `u_numflow_fix::stats::skewness_moment`, `kurtosis_moment`, `skewness` and `kurtosis` ([reports/u-numflow-fix-0.1.0.md](../reports/u-numflow-fix-0.1.0.md)), every point passes (81 failed for the first two and the same 81 for the adjusted ones), worst 4.0e-15.

The adjusted functions, not checked before part 134, have the fault of the other two at the same points: the lists of this finding in `crates/check-u-numflow/src/verify.rs` cover them too. Their checks take back the adjustment for the size of the sample, G1 = g1 sqrt(n (n - 1)) / (n - 2) and
G2 = (n - 1) ((n + 1) g2 + 6) / ((n - 2) (n - 3)) (D. N. Joanes and C. A. Gill, The Statistician 47 (1998) 183-189), to compare with the same data.

Off-grid (scratch scan, numpy `default_rng(13403)`): the 1,200 samples of finding 180; the patched crate is never wrong, worst 2e-15. **Speed:** 4.2 times as long as the release's single pass.
