# 185: anofox-statistics t_test loses digits for samples far from 0

- **Crate / version:** anofox-statistics 0.10.1 (`t_test`, Student and Welch)
- **Severity:** high (silent: a relative error in p of up to 2.7e-6 at 1e8, 3% at 1e12 times the spread); below 1e4 at most 1e-10
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** data far from 0 compared with their spread, for example times since 1970 or temperatures in kelvin that differ by little.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{Alternative, TTestKind, t_test};
fn main() {
    // Eighths, so that adding a whole number is exact and t is the same at every offset.
    let (x, y) = ([0.125, 0.5, 0.25, 0.875, 0.375], [0.625, 1.0, 0.875, 0.75, 1.25, 1.375, 0.5]);
    for a in [0.0, 1e4, 1e8, 1e12] {
        let (x, y) = (x.map(|v| v + a), y.map(|v| v + a));
        let r = t_test(&x, &y, TTestKind::Welch, Alternative::TwoSided, 0.0, None).unwrap();
        println!("plus {a:e}: t = {:?}, p = {:?}", r.statistic, r.p_value);
    }
}
```

Output:

```text
plus 0e0: t = -2.748456414210118, p = 0.021799944643958454
plus 1e4: t = -2.7484564142112946, p = 0.02179994464391578
plus 1e8: t = -2.748456419028376, p = 0.021799944469150817
plus 1e12: t = -2.748476103494748, p = 0.021799230347366104
```

## Expected

| Samples plus | Crate (t, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| 0 | -2.748456414210118, 0.021799944643958454 | -2.7484564142101187, 0.02179994464395909 | the same to 15 digits |
| 1e8 | -2.748456419028376, 0.021799944469150817 | -2.7484564142101187, 0.02179994464395909 | -2.748456419028376, 0.02179994446915146 (also wrong) |
| 1e12 | -2.748476103494748, 0.021799230347366104 | -2.7484564142101187, 0.02179994464395909 | -2.748476103494748, 0.02179923034736673 (also wrong) |

The samples' doubles are exact at every offset, so t is the same. The second route is the plain double evaluation of the dataset's tests, which
subtracts a common value first and is right at every offset.

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The sums of the samples are formed in twice the working precision (T. J. Dekker, Numer. Math. 18 (1971), 224-242), relative to the first value and in units of a power of two next to the largest distance from it (`src/utils/centered.rs`). The first values are exact, so the distance from 0 costs nothing. All points of `ttest_ind_offset` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md); worst 9.9e-15).

Off the grid: see [finding 105](105-anofox-statistics-t-test.md), half of whose cases are moved by up to 1e15 times their spread. For the one-sample and the paired test see [finding 334](334-anofox-statistics-t-test-one-sample.md).

## Notes

- Root cause: `ttest.rs` subtracts the two rounded means, and `src/utils/math.rs:10` takes each deviation from its rounded mean; at offset a each mean is off by up to
  2^-53 a. The usual method, SciPy's too, but the inputs are exact and subtracting a common value first costs nothing (such data are
  judged strictly: owner, 2026-12-24, question 7 in `docs/status.md`).
- Checklist step 2 (part 98): `_mp_ttest_ind` in `reference/rsv_reference/functions.py` (t^2 and the degrees of freedom in exact fractions),
  tested in `reference/tests/test_functions.py` against uncentred power sums of the samples written out in full, the integral of the t
  density, the one-way analysis of variance (F = t^2) and a plain double evaluation that stays inside the tolerance at every
  scale and offset.
- On `ttest_ind_offset` 22 of 24 points fail, by 2.0e-12 to 2.7e-7; list `T_TEST_OFFSET` in `crates/check-anofox-statistics/src/expected.rs`. SciPy fails 22 too.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits): seed 9804, 1,500 pairs of 5 to 40 values moved by 10^U(0, 15): 1,184 fail; worst error of t or p 9.8e-11 (offsets up to
  1e4), 7.1e-9 (to 1e6), 2.7e-6 (to 1e8), 5.9e-5 (to 1e10), 2.9% (to 1e12), and no digit right above. SciPy's are the same size.
- Gap-map row `scipy.stats.ttest_ind`.
- Nothing was sent to the crate's authors.
