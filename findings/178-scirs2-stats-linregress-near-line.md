# 178: scirs2-stats linregress loses the p-value and the standard error of points close to a line

- **Crate / version:** scirs2-stats 0.6.6 (`linregress`, in `regression/linear.rs`; without default features)
- **Severity:** high (silently wrong: p = 0 and standard error 0 for points 1e-8 off a line, where they are 1.4e-25 and 4e-9)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** samples with 1 - r^2 below about 1e-2. The relative error of the p-value grows like 1e-16 (n - 2) / (1 - r^2):
  about 1e-11 for points within 1% of a line, 1e-8 within 1e-4, everything within 1e-8.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::array;
use scirs2_stats::linregress;
fn main() {
    let x = array![1.0, 2.0, 3.0, 4.0, 5.0];
    let w = array![1.0, -1.0, 1.0, -1.0, 1.0];
    for c in [1e-2, 1e-4, 1e-6, 1e-8] {
        let (_, _, r, p, se) = linregress(&x.view(), &(&x + &(&w * c)).view()).unwrap();
        println!("y = x + {c:e} w: r {r:?}, p {p:?}, stderr {se:?}");
    }
}
```

Output:

```text
y = x + 1e-2 w: r 0.9999760008639654, p 1.4113206797090996e-7, stderr 0.003999999999998299
y = x + 1e-4 w: r 0.9999999976000001, p 1.411401855675028e-13, stderr 3.999999943436137e-5
y = x + 1e-6 w: r 0.99999999999976, p 1.4116685409045461e-19, stderr 3.999881739943268e-7
y = x + 1e-8 w: r 1.0, p 0.0, stderr 0.0
```

## Expected

| y = x + c w | Crate (p, standard error) | mpmath (true value) | SciPy `linregress` |
|---|---|---|---|
| c = 1e-2 | 1.4113206797090996e-7, 0.003999999999998299 | 1.4113206797069012e-07, 0.0039999999999999515 | 1.411320679698105e-07, 0.003999999999992778 |
| c = 1e-6 | 1.4116685409045461e-19, 3.999881739943268e-7 | 1.4114019724790805e-19, 4.0000000001890375e-07 | 1.4116686291224659e-19, 4.000251808108035e-07 |
| c = 1e-8 | 0, 0 | 1.411401946546524e-25, 3.999999975690116e-09 | 1.2004217548761418e-30, 0 |

SciPy loses the same digits. The second route is the plain double evaluation of the dataset's tests, which
takes the standard error from the residuals and stays inside the tolerance.

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). The residual sum of squares is formed from the residuals, one by one, where the
difference of the sums would cancel, and all sums in twice the working precision. Fixed in full: checked as
`scirs2_stats_fix::regression::linear::linregress` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 66 points of `linregress` pass (13 failed, with finding 177), worst 8.0e-15.

Off-grid (scratch scan, seed 12902): 600 samples 10^U(-17, -1) off a line: the release is wrong at 564, the fix at none (worst 7.0e-14); 600 samples on a line in whole numbers: wrong at 152,
the fix gives p = 0 and a standard error of 0 at all.

## Notes

- Root cause: `src/regression/linear.rs:455` computes the residual sum of squares as `ss_y - ss_xy * ss_xy / ss_x`
  and `:464` forms `1 - r * r` from the rounded r; both subtract nearly equal numbers. Summing the
  squared residuals y - a - b x, as linregress 0.5.4 does, avoids it. The same loss as in
  [finding 173](173-scirs2-stats-correlation-p-value-near-one.md) (`pearsonr`).
- Checklist step 2 (part 97): `_mp_linregress` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the uncentred normal equations and the residuals one by
  one, the null density of r and Student's t for the p-value, and a plain double evaluation that stays
  inside the tolerance at every scale and offset.
- On `linregress` 5 points fail this way: every sample with c = 0.01 (n = 3 to 30), the p-value and the
  standard error by 1.6e-12 to 2.1e-11; list `LINREGRESS_LINE` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9705, 600 samples of n = 4 to 40 within c = 10^U(-8, 0) of a line of slope 1: 495 fail (every c below 0.012), the p-value
  by more than 1e-6 in 290 (c up to 1.1e-4) and by more than 1% only for c up to 1.1e-6; NaN in 6. SciPy
  fails 494, linregress 0.5.4 only 9.
- Gap-map row `scipy.stats.linregress`, where scirs2-stats is another full match.
- Nothing was sent to the crate's authors.
