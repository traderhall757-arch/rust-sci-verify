# 175: linregress returns a wrong fit when x is below about 1e-15 or above about 1e15

- **Crate / version:** linregress 0.5.4 (`FormulaRegressionBuilder::fit`)
- **Severity:** high (silently wrong: intercept 4.5 instead of 0.27; p = 0.67 instead of 5.5e-5)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** x whose values are below about 1e-15 in size (wrong intercept, standard errors and
  p-value) or above about 1e15 (wrong slope too, intercept 0), for example times in nanoseconds since 1970
  (1.8e18) or lengths in metres at nuclear scale; y below about 1e-157 (standard errors 0) or above
  1e154 (standard errors infinite), both with p = 1.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add linregress@=0.5.4
use linregress::{FormulaRegressionBuilder, RegressionDataBuilder};
fn fit(label: &str, x: Vec<f64>, y: Vec<f64>) {
    let data = RegressionDataBuilder::new().build_from(vec![("Y", y), ("X", x)]).unwrap();
    let m = FormulaRegressionBuilder::new().data(&data).formula("Y ~ X").fit().unwrap();
    println!("{label}: params {:?}", m.parameters());
    println!("{label}: se     {:?}", m.se());
    println!("{label}: p      {:?}", m.p_values());
}
fn main() {
    // x = 0..9, y = x + 1, x - 1 in turn
    let x: Vec<f64> = (0..10).map(f64::from).collect();
    let y: Vec<f64> = (0..10).map(|i| f64::from(i) + if i % 2 == 0 { 1.0 } else { -1.0 }).collect();
    let times = |v: &[f64], s: f64| v.iter().map(|a| s * a).collect::<Vec<_>>();
    for s in [1e-15, 1e-17, 1e16] { fit(&format!("x * {s:e}"), times(&x, s), y.clone()); }
    for s in [1e-170, 1e160] { fit(&format!("y * {s:e}"), x.clone(), times(&y, s)); }
}
```

Output (intercept first, then slope):

```text
x * 1e-15: params [0.2727272727272736, 939393939393939.5]
x * 1e-15: se     [0.6470956516382615, 121212121212121.25]
x * 1e-15: p      [0.6845127332764747, 5.4840529985137045e-5]
x * 1e-17: params [4.500000000000001, 9.393939393939392e16]
x * 1e-17: se     [1.5345818518590326, 5.3427282328754856e16]
x * 1e-17: p      [0.01892863559561017, 0.11675460138087813]
x * 1e16: params [0.0, 9.824561403508774e-17]
x * 1e16: se     [0.0, 6.2164595396109075e-18]
x * 1e16: p      [1.0, 0.6685994205282537]
y * 1e-170: params [2.7272727272726873e-171, 9.393939393939403e-171]
y * 1e-170: se     [0.0, 0.0]
y * 1e-170: p      [1.0, 1.0]
y * 1e160: params [2.727272727272686e159, 9.393939393939403e159]
y * 1e160: se     [inf, inf]
y * 1e160: p      [1.0, 1.0]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `linregress` |
|---|---|---|---|
| x * 1e-17, intercept | 4.500000000000001 | 0.27272727272727276 | 0.2727272727272734 |
| x * 1e-17, slope p | 0.11675460138087813 | 5.4840529985136544e-05 | 5.4840529985136686e-05 |
| x * 1e16, slope | 9.824561403508774e-17 | 9.393939393939394e-17 | 9.393939393939394e-17 |
| x * 1e16, intercept | 0 | 0.2727272727272727 | 0.2727272727272725 |
| y * 1e160, slope standard error | inf | 1.2121212121212122e159 | inf |

Multiplying x by a constant divides the slope and its standard error by it and changes nothing else. For
y * 1e160 SciPy overflows too; mpmath and the plain double evaluation of the dataset's tests, which scales the
samples first, agree.

## Notes

- Root cause: `src/lib.rs:1116` takes the pseudo-inverse of the matrix [1, x] through its singular
  values. When the column x is more than about 1e16 times smaller or larger than the column of ones, the
  smaller singular value is lost in rounding and the fit loses one of its two parameters (the intercept for
  large x). Centring and scaling the columns first avoids it. For extreme y the residual sum of squares
  underflows or overflows, and the clamp of [finding 101](101-linregress-p-values.md) turns that into p = 1.
- Checklist step 2 (part 97): `_mp_linregress` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the uncentred normal equations and the residuals one by
  one, the null density of r and Student's t for the p-value, and a plain double evaluation that stays
  inside the tolerance at every scale and offset.
- On `linregress` 8 points fail this way: the n = 10 sample with x times 1e-20, 1e-160, 1e-200, 1e100 and
  1e200, and with y times 1e-160, 1e-200 and 1e200; list `SIZE` in
  `crates/check-linregress/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound): seed 9703, n = 4 to 40 with values of size 1. x times 10^U(-220, 220), 450 fits: 420 fail, all with a factor below
  4.9e-16 or above 1.5e15; the 30 with a factor from 1.4e-14 to 4.6e14 pass. y times 10^U(-220, 220), 450 fits: 278 fail,
  those with a factor below 3.2e-16 (p-value, finding 101; the standard errors from about 1e-157 down) or
  above 4.1e154. SciPy fails for x or y below about 1e-156 or above 1e154.
- Gap-map row `scipy.stats.linregress`.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the linregress patch](../fixes/linregress/0001-Fit-in-twice-the-working-precision-at-every-size-and.patch), held, not submitted (rule 8).
The columns have units of their own in the new fit (finding 101, "Fix"), and the ratios that the p-values need are formed in those units, so the squares neither overflow nor underflow and no column looks singular beside another. Fixed in full: checked as
`linregress_fix::fit_low_level_regression_model` ([reports/linregress-fix-0.1.0.md](../reports/linregress-fix-0.1.0.md)), all 8 points pass. Off the grid: the scan of finding 101, and the same data in units from 1e-319 to 1e306, in `crates/check-linregress/src/fix.rs`.
