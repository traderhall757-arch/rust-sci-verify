# 101: linregress p-values are wrong when a standard error is below 2.2e-16, and offset x loses digits

- **Crate / version:** linregress 0.5.4 (`FormulaRegressionBuilder::fit`, `RegressionModel::p_values`, `se`, `parameters`)
- **Severity:** high (silently wrong: p = 0.99994 where the true p-value is 1.9e-9)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** (1) any fit with a parameter standard error below 2.2e-16 (data with a small y scale): the t statistic, and so the p-value, is wrong; (2) x with a large offset (x = 1e8 + i): slope and intercept 1.6e-8 off, standard errors 2e-9, p up to 1.8e-6 (SciPy stays below 2e-13); (3) large degrees of freedom: p about 3e-12 off.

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
    // y = s * (x + (-1)^i): slope s, intercept 0, residuals +-s
    let x: Vec<f64> = (0..10).map(|i| i as f64).collect();
    for s in [1.0, 1e-20] {
        let y: Vec<f64> = (0..10).map(|i| s * (i as f64 + if i % 2 == 0 { 1.0 } else { -1.0 })).collect();
        fit(&format!("scale {s:e}"), x.clone(), y);
    }
    // ill-conditioned x = 1e8 + i, same y as scale 1
    let x2: Vec<f64> = (0..10).map(|i| 1e8 + i as f64).collect();
    let y2: Vec<f64> = (0..10).map(|i| i as f64 + if i % 2 == 0 { 1.0 } else { -1.0 }).collect();
    fit("x=1e8+i", x2, y2);
}
```

Output:

```text
scale 1e0: params [0.27272727272726893, 0.9393939393939402]
scale 1e0: se     [0.6470956516382614, 0.12121212121212128]
scale 1e0: p      [0.6845127332764802, 5.484052998513688e-5]
scale 1e-20: params [2.7272727272726876e-21, 9.393939393939403e-21]
scale 1e-20: se     [6.470956516382615e-21, 1.212121212121213e-21]
scale 1e-20: p      [0.9999905007117561, 0.9999672802083412]
x=1e8+i: params [-93939395.12677225, 0.9393939539949945]
x=1e8+i: se     [12121212.690979566, 0.12121212145525015]
x=1e8+i: p      [5.484054346399047e-5, 5.484052467562708e-5]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `linregress` |
|---|---|---|---|
| scale 1e-20, slope p | 0.9999672802083412 | 5.484052998513655e-05 | 5.484052998513635e-05 |
| scale 1e-20, intercept p | 0.9999905007117561 | 0.6845127332764783 | (not returned) |
| x = 1e8 + i, slope | 0.9393939539949945 | 0.9393939393939394 | 0.9393939393939394 |
| x = 1e8 + i, intercept | -93939395.12677225 | -93939393.66666667 | -93939393.66666667 |
| x = 1e8 + i, intercept p | 5.484054346399047e-5 | 5.484054877350211e-05 | (not returned) |

mpmath: exact OLS in rationals, standard errors by sqrt in mpmath, p =
I_{nu/(nu+t^2)}(nu/2, 1/2) by `mpmath.betainc` at 50 digits (same doubles at 100). The t
statistic does not depend on the y scale, so the p-values at scale 1e-20 equal those at
scale 1. Second route: 2 x the t tail by `mpmath.quad` of the t density gives 5.484052998513653e-05.

## Notes

- Root causes: `src/lib.rs:925` divides by `y.max(std::f64::EPSILON)`, clamping every
  standard error below 2.2e-16; `src/lib.rs:1116` solves the least-squares problem with a
  `pseudo_inverse` of the uncentred [1, x] design matrix, which is ill-conditioned for
  offset x; `src/stats.rs:107` computes the t tail with the ln-gamma prefactor cancellation of
  [finding 010](010-statrs-students-t.md).
- Off-grid (scratch scan, seed 6311): (a) 120 fits with y scale 10^U(-30, 5): 52 have p
  error above 1e-6, exactly those with a standard error at or below 9.1e-17; (b) 80 fits with x
  offset 10^U(0, 10): worst slope error 1e-14, 1.1e-12, 1.5e-9, 5.2e-9 and 2.8e-7 and worst
  slope p error 1.8e-13, 3.6e-12, 3.7e-9, 1.7e-8 and 1.7e-6 for offsets up to 1e2, 1e4, 1e6, 1e8
  and 1e10; SciPy stays at or below 1.2e-13 and 1.7e-13 throughout.
- A perfect fit gives standard errors of about 3e-15 instead of 0. The correlation r is not
  returned (take sqrt(R^2) with the slope's sign).
- Gap-map row `scipy.stats.linregress` (wrong).
