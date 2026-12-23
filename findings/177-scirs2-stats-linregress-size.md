# 177: scirs2-stats linregress refuses small x and returns slope 0 or p = 1 for large values

- **Crate / version:** scirs2-stats 0.6.6 (`linregress`, in `regression/linear.rs`; without default features)
- **Severity:** high (silently wrong: slope 0, r = 0 and p = 1 where r = 0.8, above 1e154); medium for small x (an error)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** x whose sum of squared deviations is at most 2.2e-16, that is, spreads below about 1e-8 (lengths in metres of
  nanometre size): the error "No variation in input x". Values of x or y above about 1e154: slope 0 or
  r = 0 with p = 1. Values of y below about 1e-157: r infinite or slightly off, p NaN.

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
| x * 1e155 | 0, 0, 1 | 8e-156, 0.8, 0.10408803866182785 | 0, 0, 1 |
| y * 1e-170 | 8e-171, inf, NaN | 8e-171, 0.8, 0.10408803866182786 | 8e-171, 0, 1 |

r and p do not change when a sample is multiplied by a constant. SciPy fails at the extremes as
well; the second route there is the plain double evaluation of the dataset's tests, which scales the
samples by powers of two first and is right at every scale.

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
- No patch is written here; nothing was sent to the crate's authors.
