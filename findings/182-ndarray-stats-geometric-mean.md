# 182: ndarray-stats geometric_mean loses digits for samples of 1e4 values and more

- **Crate / version:** ndarray-stats 0.7.0 (`SummaryStatisticsExt::geometric_mean`)
- **Severity:** low (inaccuracy: up to 8.9e-10 relative for 1e6 values, never above 1e-6)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** samples from about 1e4 values on, growing with the length and with |log x|: 1.4e-13 for 1e5 copies of 3, 8.2e-12 for 1e5
  copies of 1e300. Zeros and negative values give SciPy's answers (0 and NaN).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add ndarray-stats@=0.7.0 ndarray@=0.17.2
use ndarray::Array1;
use ndarray_stats::SummaryStatisticsExt;
fn main() {
    for (v, n) in [(1e300, 100_000), (3.0, 100_000), (3.0, 1_000_000)] {
        println!("{n} times {v:e}: {:?}", Array1::from_elem(n, v).geometric_mean().unwrap());
    }
}
```

Output:

```text
100000 times 1e300: 1.0000000000081617e300
100000 times 3e0: 2.9999999999995772
1000000 times 3e0: 3.0000000000014797
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `gmean` |
|---|---|---|---|
| 1e5 copies of 1e300 | 1.0000000000081617e300 | 1e300 | 1.0000000000002036e300 |
| 1e5 copies of 3 | 2.9999999999995772 | 3 | 3.0000000000000004 |
| 1e6 copies of 3 | 3.0000000000014797 | 3 | 2.9999999999999996 |

The geometric mean of equal values is that value.

## Notes

- Root cause: `src/summary_statistics/means.rs:101` takes exp of ndarray's `mean` of the logs, and ndarray's `sum` keeps eight running
  sums (`ndarray-0.17.2/src/numeric/impl_numeric.rs:36`), each with a rounding error that grows with n / 8. The same loss as in
  [finding 118](118-statrs-geometric-mean.md), about 8 times later.
- Checklist step 2 (part 97): `_mp_gmean` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the n-th root of the exact rational product, and a plain
  double evaluation with a compensated sum that stays inside the tolerances.
- On `gmean` 11 of 38 points fail, by 1.3e-13 to 6.0e-11, and on `gmean_wide` 10 of 28, by 5.7e-12 to 2.3e-10, all with at least 1e4
  values; lists `GMEAN` and `GMEAN_WIDE` in `crates/check-ndarray-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9709, 500 patterns of 10 values 10^U(c - 0.5, c + 0.5), c uniform in (-300, 300), repeated 1 to 1e5 times: 238
  fail, none of 230 up to n = 1e3, 56 of 80 at 1e4, 91 of 99 at 1e5 and all 91 at 1e6; worst errors 1.1e-11, 6.4e-11 and 8.9e-10. Random samples
  without repetition: 0 of 12 fail at n = 1e4 (seed 9710). SciPy passes all 512.
- Gap-map row `scipy.stats.gmean`, where ndarray-stats is the other full match.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the ndarray-stats patch](../fixes/ndarray-stats/0001-Fix-the-skewness-kurtosis-and-geometric-mean-of-ndar.patch), held, not submitted (rule 8).
The sum of the logarithms keeps its rounding errors (Neumaier's sum). Fixed in full: checked as `ndarray_stats_fix::SummaryStatisticsExt::geometric_mean` ([reports/ndarray-stats-fix-0.1.0.md](../reports/ndarray-stats-fix-0.1.0.md)), all points of `gmean` and `gmean_wide` pass (21 failed), worst 1.5e-14 and 1.4e-13. Off-grid (seed 13403): for 1e6 values
the release is off by 4.9e-13 to 1.1e-9, the patched crate by at most 5.4e-14. It takes 1.1 to 1.25 times as long. Not changed: `harmonic_mean` and `mean`, which add in the same plain way (`docs/status.md`, part 134, "Seen, not fixed").
