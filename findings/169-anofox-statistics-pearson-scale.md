# 169: anofox-statistics pearson is wrong for samples of very small or very large values

- **Crate / version:** anofox-statistics 0.10.1 (`correlation::pearson`)
- **Severity:** medium (silently wrong just above the underflow: r = 0.614 where it is 0.468; mostly NaN)
  Was high until part 124 (2026-12-26): deviations below 1e-155 or above 1e154 are needed. 20,000 samples with x and y each of any size from 1e-149 to 1e149 (part 124) keep r and p to 8e-13 (rule in [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** samples whose largest deviation is below about 1e-155 or above about 1e154. NaN
  for most; between about 1e-162 and 1e-155 a finite, wrong r and p. `spearman` and `kendall` use ranks and
  are not affected.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::correlation::pearson;
fn main() {
    let (x, y) = ([1.0, 2.0, 3.0, 4.0, 5.0], [2.0, 1.0, 4.0, 3.0, 5.0]); // r = 0.8
    for s in [1.0, 1e-160, 1e-161, 1e-170, 1e153, 1e155] {
        let r = pearson(&x.map(|v| s * v), &y.map(|v| s * v), None).unwrap();
        println!("times {s:e}: r = {:?}, p = {:?}", r.estimate, r.p_value);
    }
}
```

Output:

```text
times 1e0: r = 0.7999999999999998, p = 0.10408803866182774
times 1e-160: r = 0.8, p = 0.10408803866182766
times 1e-161: r = 0.805, p = 0.10028966452764972
times 1e-170: r = NaN, p = NaN
times 1e153: r = 0.7999999999999999, p = 0.10408803866182775
times 1e155: r = NaN, p = NaN
```

## Expected

| Samples times | Crate (r, p) | mpmath (true value) | SciPy |
|---|---|---|---|
| 1e-160 | 0.8, 0.10408803866182766 | 0.8, 0.10408803866182786 | 0.7999999999999997, 0.10408803866182799 |
| 1e-161 | 0.805, 0.10028966452764972 | 0.8, 0.10408803866182784 | 0.8, 0.10408803866182782 |
| 1e-170 | NaN, NaN | 0.7999999999999999, 0.10408803866182788 | 0.8, 0.10408803866182782 |
| 1e155 | NaN, NaN | 0.8, 0.10408803866182785 | 0.7999999999999998, 0.10408803866182799 |

r does not change when a sample is multiplied by a constant.

## Fix

Part 132 (2027-01-02), in [the anofox-statistics patch](../fixes/anofox-statistics/0001-Fix-t-tests-correlations-chi-squared-rank-tests-and-.patch), held, not submitted (rule 8), copied in `crates/anofox-statistics-fix`. The sums of the samples are formed in twice the working precision (T. J. Dekker, Numer. Math. 18 (1971), 224-242), relative to the first value and in units of a power of two next to the largest distance from it (`src/utils/centered.rs`). So no square leaves the range of a double. All points of `pearsonr` pass ([reports/anofox-statistics-fix-0.1.0.md](../reports/anofox-statistics-fix-0.1.0.md)).

Off the grid: see [finding 088](088-anofox-statistics-correlation-p-value.md), whose scans hold sizes from 1e-290 to 1e290.

## Notes

- Root cause: `src/correlation/mod.rs` (`variance`) and `pearson.rs:71` square and multiply the
  deviations without scaling them first. Squares below 2.2e-308 lose digits and then vanish,
  squares above 1.8e308 are inf; `pearson.rs:57` then answers NaN, as for a constant sample. SciPy
  divides by the largest value first.
- Checklist step 2 (part 96): `_mp_corr_test` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the centred formula for r, the null density of r
  itself for the p-value (closed forms for n = 3 and 4, quadrature above), and a plain double
  evaluation that stays inside the tolerances.
- On `pearsonr` 3 of 61 two-sided points fail this way: the n = 5 sample times 1e-160 (r off by 1.2e-4),
  1e-200 and 1e200 (NaN); times 1e-9 and 1e100 pass. List `PEARSON_SCALE` in
  `crates/check-anofox-statistics/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9605, 1,500 samples of n = 4 to 40 of size
  10^U(-220, 220): 401 fail, 382 with NaN and 19 with a finite value (largest value 1e-161.2 to
  about 1e-155; worst r = 0.6136 for 0.4675, p = 1.9e-4 for 7.0e-3). All samples with
  largest value 1e-154.7 to 1e153.6 pass.
- Gap-map row `scipy.stats.pearsonr`.
- Nothing was sent to the crate's authors.
