# 174: scirs2-stats pearsonr gives r = 0 and p = 1 for large values and an error for small ones

- **Crate / version:** scirs2-stats 0.6.6 (`pearsonr`, `pearson_r`, `point_biserialr`, `partial_corrr`; without default features)
- **Severity:** high (silently wrong: r = 0, p = 1 where r = 0.8, for values above about 1e77); medium below about 1e-8 (an error)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** samples whose sum of squared deviations is at most 2.2e-16, that is, spreads below
  about 1e-8 (lengths in metres of nanometre size): an error "zero variance". Spreads from about 1e77 to
  1e154: r = 0, p = 1. Above that: NaN.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::pearsonr;
fn main() {
    let (x, y) = (array![1.0, 2.0, 3.0, 4.0, 5.0], array![2.0, 1.0, 4.0, 3.0, 5.0]); // r = 0.8
    for s in [1.0, 1e-8, 1e-9, 1e76, 1e77, 1e154] {
        match pearsonr(&(&x * s).view(), &(&y * s).view(), "two-sided") {
            Ok(r) => println!("times {s:e}: {r:?}"),
            Err(e) => println!("times {s:e}: {}", e.to_string().lines().next().unwrap()),
        }
    }
}
```

Output:

```text
times 1e0: (0.8, 0.10408803866182766)
times 1e-8: (0.8, 0.10408803866182766)
times 1e-9: Computation error: Numerical instability detected in correlation calculation. Cannot compute correlation when one or both variables have zero variance. Check that your data has sufficient variation.
times 1e76: (0.7999999999999999, 0.10408803866182775)
times 1e77: (0.0, 1.0)
times 1e154: (NaN, NaN)
```

## Expected

| Samples times | Crate (r, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| 1e-9 | error "zero variance" | 0.8, 0.10408803866182784 | 0.8, 0.10408803866182782 |
| 1e77 | 0, 1 | 0.7999999999999999, 0.10408803866182786 | 0.8000000000000002, 0.10408803866182766 |
| 1e154 | NaN, NaN | 0.8, 0.10408803866182785 | 0.8000000000000002, 0.10408803866182766 |

r does not change when a sample is multiplied by a constant.

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). The deviations are taken in units of a power of two next to the largest
one, so no size of the data overflows or underflows, and only constant samples give the error. Fixed in full, `pearson_r` included: checked as
`scirs2_stats_fix::correlation::pearsonr` and `pearson_r` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), every point passes, worst 3.9e-15. The new datasets show the same fault at 3 points each of `point_biserialr` (values
of y around 1e-200, 1e-160 and 1e200) and `partial_corrr` (1e-9, 1e-200 and 1e200), which pass as well.

Off-grid (scratch scan, seed 12902): 600 samples, x and y each of its own size 10^U(-300, 300): the release is wrong at 589 for `pearsonr` and 581 for `pearson_r`, the fix at none (worst 9.2e-15).

## Notes

- Root cause: `src/correlation.rs:169` compares the sums of squares with `F::epsilon()`, a relative
  quantity, as if it were an absolute limit; `:177` multiplies the two sums before the square root, which overflows
  from sums of about 1e154 on and gives sum_xy / inf = 0. Two square roots, or scaling the samples
  first as SciPy does, avoid both.
- Checklist step 2 (part 96): `_mp_corr_test` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the centred formula for r, the null density of r
  itself for the p-value (closed forms for n = 3 and 4, quadrature above), and a plain double
  evaluation that stays inside the tolerances.
- On `pearsonr` 5 points fail this way: the n = 5 sample times 1e-9, 1e-160 and 1e-200 (an error), 1e100
  (r = 0, p = 1) and 1e200 (NaN); list `PEARSON_SCALE` in
  `crates/check-scirs2-stats/src/expected.rs`. `spearmanr` works on ranks and is not affected.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9605, 1,500 samples of n = 4 to 40 of size
  10^U(-220, 220): 1,198 fail: 720 errors (largest value up to 1e-8.2), 273 with r = 0 and p = 1 (from
  1e77.1) and 205 NaN. All with largest value from 1e-7.9 to 1e76.8 pass.
- Gap-map row `scipy.stats.pearsonr`, where scirs2-stats is the other full match.
- Nothing was sent to the crate's authors.
