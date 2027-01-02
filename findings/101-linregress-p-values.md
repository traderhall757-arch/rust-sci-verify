# 101: linregress p-values are wrong when a standard error is below 2.2e-16, and offset x loses digits

- **Crate / version:** linregress 0.5.4 (`FormulaRegressionBuilder::fit`, `RegressionModel::p_values`, `se`, `parameters`)
- **Severity:** high (silently wrong: p = 0.99997 where the true p-value is 5.5e-5)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** (1) any fit with a parameter standard error below 2.2e-16 (y of about 1e-15 or less): that
  parameter's p-value. (2) x far from 0 compared with its spread: slope and intercept 2.8e-8 off at x = 1e8 + i, 2.3e-6
  at 1e10 + i, the p-value 1.8e-7 and 1.4e-5. (3) Points exactly on a line: standard errors and p-value of
  about 1e-16 to 1e-15 instead of 0.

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
    fit("as they are", x.clone(), y.clone());
    fit("y * 1e-20", x.clone(), y.iter().map(|a| 1e-20 * a).collect());
    fit("x + 1e8", x.iter().map(|a| 1e8 + a).collect(), y.clone());
    fit("line y = 2x", vec![1.0, 2.0, 3.0], vec![2.0, 4.0, 6.0]);
}
```

Output (intercept first, then slope):

```text
as they are: params [0.27272727272726893, 0.9393939393939402]
as they are: se     [0.6470956516382614, 0.12121212121212128]
as they are: p      [0.6845127332764802, 5.484052998513688e-5]
y * 1e-20: params [2.7272727272726876e-21, 9.393939393939403e-21]
y * 1e-20: se     [6.470956516382615e-21, 1.212121212121213e-21]
y * 1e-20: p      [0.9999905007117561, 0.9999672802083412]
x + 1e8: params [-93939395.12677225, 0.9393939539949945]
x + 1e8: se     [12121212.690979566, 0.12121212145525015]
x + 1e8: p      [5.484054346399047e-5, 5.484052467562708e-5]
line y = 2x: params [-8.881784197001252e-16, 2.0000000000000004]
line y = 2x: se     [1.5168534230091647e-15, 7.021666937153403e-16]
line y = 2x: p      [0.6627702041071151, 2.2350660035857907e-16]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `linregress` |
|---|---|---|---|
| y * 1e-20, slope p | 0.9999672802083412 | 5.484052998513655e-05 | 5.484052998513635e-05 |
| x + 1e8, slope | 0.9393939539949945 | 0.9393939393939394 | 0.9393939393939394 |
| x + 1e8, intercept | -93939395.12677225 | -93939393.66666667 | -93939393.66666667 |
| line, slope standard error | 7.021666937153403e-16 | 0 | 0 |

The t statistic does not depend on the scale of y, so the p-values at 1e-20 are those at scale 1; and moving x
changes neither the slope nor its p-value.

## Notes

- Root causes: `src/lib.rs:925` divides by `y.max(std::f64::EPSILON)`, which replaces every standard
  error below 2.2e-16 by 2.2e-16; `src/lib.rs:1116` solves the least-squares problem with a
  `pseudo_inverse` of the uncentred [1, x] matrix, which is ill-conditioned for offset x and never
  leaves residuals of exactly 0. `src/stats.rs:107` computes the t tail with the ln-gamma prefactor of
  [finding 010](010-statrs-students-t.md); p is up to 3e-12 off at n = 1e5 (part 63b).
- Checklist step 2 (part 97): `_mp_linregress` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the uncentred normal equations and the residuals one by
  one, the null density of r and Student's t for the p-value, and a plain double evaluation that stays
  inside the tolerance at every scale and offset.
- On `linregress` 12 points fail this way: x = loc + i for loc from 1e4 on (8), y times 1e-20 (1) and the
  exact lines (3); lists `OFFSET`, `SMALL_Y` and `LINES` in `crates/check-linregress/src/expected.rs`. The other
  10 failing points are findings [175](175-linregress-extreme-size.md) and
  [176](176-linregress-constant-x.md). On samples near a line the crate is better than SciPy, because
  it works from the residuals (scan below).
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance or, where larger, the point's own rounding bound), n = 4 to 40: seed 9701, 600 fits with y times 10^U(-30, 5): the p-value is off by more than 1e-6
  in 277, exactly those with a slope standard error below 2.2e-16 (at most 1.94e-16; every passing one is
  at least 2.4e-16), and by just more than the tolerance (1.0e-12 and 1.1e-12) in 2 others. Seed 9702, 600 fits with x moved by 10^U(0, 12): 462 fail, from an offset of 40 on; the worst slope
  error is 2.8e-10, 8.2e-9, 5.2e-7, 9.4e-5 and 3.7e-3 for offsets up to 1e4, 1e6, 1e8, 1e10 and 1e12, where SciPy stays below 2e-15
  up to 1e8 and reaches 9e-8 at 1e12. Seed 9705, 600 samples within c = 10^U(-8, 0) of a line: 9
  fail (SciPy: 494).
- The correlation r is not returned, so the check leaves that output out.
- Gap-map row `scipy.stats.linregress`.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the linregress patch](../fixes/linregress/0001-Fit-in-twice-the-working-precision-at-every-size-and.patch), held, not submitted (rule 8).
The fit is new (`src/least_squares.rs`): each column relative to its first value, where there is an intercept to make up for that, and in units of a power of two near its size, both exact; then the columns are made orthogonal in turn with numbers of twice the digits of a double
(T. J. Dekker, Numer. Math. 18 (1971) 224-242). Residuals that are only rounding errors are 0, so points on a line have standard errors of 0. The p-value has a new tail of Student's t distribution (`src/stats.rs`; DLMF 8.17.20 and A. R. DiDonato and A. H. Morris, ACM Trans. Math.
Softw. 18 (1992) 360-373), which keeps the digits of small p-values. Fixed in full: checked as `linregress_fix::fit_low_level_regression_model` ([reports/linregress-fix-0.1.0.md](../reports/linregress-fix-0.1.0.md)), all 66 points pass (12 failed through this fault), worst 6.6e-15, and 2.9e-16 without the p-value.

Off-grid (scratch scan, numpy `default_rng(13402)`, reference mpmath with 60 digits from the normal equations): 600 fits with one to four regressors, 100 each of ordinary data, regressors and regressand far from 0, columns of sizes from 1e-140 to 1e140, points near a plane, and 200 points.
Judged with 1e-12, the release is wrong for 327 p-values with regressors far from 0, 242 with a regressand far from 0, 347 for the columns of different sizes and 165 near a plane. The patched crate is never wrong: worst 6.1e-14 for the p-values and about 3e-16 for everything else.

**What changes for users:** a fit takes 1.1 to 1.2 times as long for 10 points and 2.2 to 2.6 times for 1,000. Where regressors depend on each other the fit still has the smallest parameters that give the best prediction, as before. Three values in upstream's tests and
documentation were rounding errors and are corrected: p-values of 1.7e-28 and 2.5e-31 for points on a line are 0, and parameters like -0.03703703703703709 end in the right digit. Regressors that differ by a part in 1e13 or sit at 1e15 give exact parameters for points on a plane.
**What stays:** a residual below about 1e-30 of the largest value times the number of points counts as 0, more where regressors are nearly the same,
so a point 1 away from a line through values of 1e31 counts as on it.
