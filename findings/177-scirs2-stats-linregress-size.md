# 177: scirs2-stats linregress refuses small x and returns slope 0 or p = 1 for large values

- **Crate / version:** scirs2-stats 0.6.6 (`linregress`, in `regression/linear.rs`; without default features)
- **Severity:** high (silently wrong: r = 0 and p = 1 where r = 0.8, once the sizes of x and y multiply to more than about 1e154; slope 0 for x above 1e154); medium for small x (an error)
  **Kept high in part 124** (2026-12-26): these are ordinary sizes by the rule on extreme numbers ([README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** x whose sum of squared deviations is at most 2.2e-16, that is, spreads below about 1e-8 (lengths in metres of
  nanometre size): the error "No variation in input x". Values of x above about 1e154: slope 0. Values of x and y whose sizes
  multiply to more than about 1e154, such as 1e77 and 1e77 or 1e100 and 1e60: r = 0 with p = 1. Values of y below about 1e-157: r infinite or slightly off, p NaN.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array1, array};
use scirs2_stats::linregress;
fn main() {
    let (x, y) = (array![1.0, 2.0, 3.0, 4.0, 5.0], array![2.0, 1.0, 4.0, 3.0, 5.0]); // r = 0.8
    let show = |label: &str, x: &Array1<f64>, y: &Array1<f64>| match linregress(&x.view(), &y.view()) {
        Ok(r) => println!("{label}: {r:?}"),
        Err(e) => println!("{label}: {}", e.to_string().lines().next().unwrap()),
    };
    show("as they are", &x, &y);
    for s in [1e-8, 1e-9, 1e155] { show(&format!("x * {s:e}"), &(&x * s), &y); }
    for s in [1e-170, 1e155] { show(&format!("y * {s:e}"), &x, &(&y * s)); }
}
```

Output (slope, intercept, r, p, standard error):

```text
as they are: (0.8, 0.5999999999999996, 0.8, 0.10408803866182766, 0.3464101615137754)
x * 1e-8: (80000000.00000001, 0.5999999999999996, 0.8, 0.10408803866182766, 34641016.15137754)
x * 1e-9: Computation error: No variation in input x (x values are all identical)
x * 1e155: (0.0, 3.0, 0.0, 1.0, NaN)
y * 1e-170: (8e-171, 5.999999999999998e-171, inf, NaN, 0.0)
y * 1e155: (8e154, 5.999999999999999e154, 0.0, 1.0, NaN)
```

## Expected

| Input | Crate (slope, r, p) | mpmath (true value) | SciPy `linregress` |
|---|---|---|---|
| x * 1e-9 | error | 8e8, 0.8, 0.10408803866182785 | 8e8, 0.7999999999999999, 0.10408803866182788 |
| x * 1e77, y * 1e77 | 0.8, 0, 1 | 0.8, 0.8, 0.10408803866182786 | 0.7999999999999999, 0, 1 (also wrong) |
| x * 1e155 | 0, 0, 1 | 8e-156, 0.8, 0.10408803866182785 | 0, 0, 1 |
| y * 1e-170 | 8e-171, inf, NaN | 8e-171, 0.8, 0.10408803866182786 | 8e-171, 0, 1 |

r and p do not change when a sample is multiplied by a constant. SciPy fails at the extremes as
well; the second route there is the plain double evaluation of the dataset's tests, which scales the
samples by powers of two first and is right at every scale.

## Fix

Milestone 14, part 129 (2026-12-27): [the second scirs2-stats patch](../fixes/scirs2-stats/0002-Fix-the-correlations-linregress-and-Student-s-t-tail.patch), held, not submitted (rule 8). `linregress` takes x and y each in units of its own power of two and scales the slope, the
intercept and the standard error back at the end; only a constant x gives the error. Fixed in full: checked as `scirs2_stats_fix::regression::linear::linregress`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 66 points of `linregress` pass (13 failed, with finding 178), worst 8.0e-15.

Off-grid (scratch scan, seed 12902): 600 samples, x and y each of its own size 10^U(-300, 300), 1e77 and 1e77 among such sizes: the release is wrong at 538 in some result,
the fix at none (worst 1.0e-14; a slope beyond the largest double is infinite, as it must be). The exact sums cost time: 0.64 instead of 0.33 microseconds for 10 pairs, 19 instead of 1.8 for 1,000.

## Notes

- Root cause: `src/regression/linear.rs:438` compares the sum of squares of x with `F::epsilon()`, a relative
  quantity, as if it were an absolute limit (the same mistake as in
  [finding 174](174-scirs2-stats-pearsonr-scale.md)); the sums of squares themselves overflow above
  1e154 and underflow below about 1e-160.
- Checklist step 2 (part 97): `_mp_linregress` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the uncentred normal equations and the residuals one by
  one, the null density of r and Student's t for the p-value, and a plain double evaluation that stays
  inside the tolerance at every scale and offset.
- On `linregress` 8 points fail this way: the n = 10 sample with x times 1e-9, 1e-20, 1e-160, 1e-200 (the error) and
  1e200, and with y times 1e-160, 1e-200 and 1e200; list `LINREGRESS_SIZE` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9703, n = 4 to 40 with values of size 1. x times 10^U(-220, 220), 450 fits: the error in 215 (every factor up to
  6.1e-10), wrong values in 56 (from 1.2e153); the 179 between 2.9e-8 and 1.8e151 pass. y times 10^U(-220, 220), 450 fits: 138 fail, below
  3.3e-158 or above 1e154.
- Gap-map row `scipy.stats.linregress`, where scirs2-stats is another full match.
- Added in part 124: r is formed as s_xy / sqrt(s_xx s_yy), and the product under the root overflows long before either sum does. The scans above changed x or y alone, so they missed it.
  Scratch scan (not committed, rule 6; xorshift64, seed 12403): 20,000 samples of 5 to 34 values, x and y each of its own size 10^U(-149, 149): 9,337 give the error, 2,418 r = 0 and p = 1 (one of them for a true p of 3.7e-8), and the other 8,245 are right. mpmath
  computes the new row of the table with 50 and with 100 digits.
- Nothing was sent to the crate's authors.
