# 105: anofox-statistics t_test p-values and confidence limits have about 11 correct digits

- **Crate / version:** anofox-statistics 0.10.1 (`t_test`); the t tail and quantile come from statrs 0.18.0 (`StudentsT::sf`, `inverse_cdf`)
- **Severity:** low (inaccuracy: relative error up to 1.5e-11 in p, 1.8e-11 in the confidence limits)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** Student and Welch tests with df from about 30 upward: p up to 1.5e-11 off and confidence limits up to 1.8e-11 off (allowance 3.3e-12 and 3.0e-13 = 4 x SciPy); the statistic t up to 4.3e-12 off from the naive mean.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{t_test, Alternative, TTestKind};

fn main() {
    // x: 0,1,...,9 repeated (n = 2000); y: same pattern + shift (n = 3000)
    for shift in [0.25, 0.05] {
        let x: Vec<f64> = (0..2000).map(|i| (i % 10) as f64).collect();
        let y: Vec<f64> = (0..3000).map(|i| (i % 10) as f64 + shift).collect();
        let r = t_test(&x, &y, TTestKind::Student, Alternative::TwoSided, 0.0, Some(0.95)).unwrap();
        let ci = r.conf_int.unwrap();
        println!("shift {shift}: t = {:?}, df = {:?}, p = {:?}, ci = [{:?}, {:?}]",
                 r.statistic, r.df, r.p_value, ci.lower, ci.upper);
    }
}
```

Output:

```text
shift 0.25: t = -3.014510362774149, df = 4998.0, p = 0.0025868677010731844, ci = [-0.41258351321848125, -0.08741648678151875]
shift 0.05: t = -0.6029020725522573, df = 4998.0, p = 0.5466011921562182, ci = [-0.2125835132182679, 0.11258351321869459]
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `ttest_ind` |
|---|---|---|---|
| shift 0.25, p | 0.0025868677010731844 | 0.0025868677010770073 | 0.0025868677010770042 |
| shift 0.25, CI lower | -0.41258351321848125 | -0.41258351321857994 | -0.4125835132185799 |
| shift 0.05, t | -0.6029020725522573 | -0.6029020725548301 | -0.6029020725548276 |
| shift 0.05, p | 0.5466011921562182 | 0.5466011921538443 | 0.546601192153846 |

mpmath: t exactly (rationals, sqrt at 50 digits), p as the regularized incomplete beta
function at 50 digits and, second route, 1 - 2 x `mpmath.quad` of the t density from 0 to
|t|; the confidence limits from `findroot` on the beta function; same doubles at 100 digits.

## Notes

- Root causes: `src/utils/math.rs:10` computes the mean with a naive `iter().sum()` (the
  t error); `ttest.rs:312` and `:320` call statrs 0.18.0 `StudentsT::sf`, whose `beta_reg`
  prefactor cancels for large df ([finding 010](010-statrs-students-t.md), same code in
  0.18.0); `ttest.rs:348` calls `inverse_cdf`, which goes through `inv_beta_reg`
  ([finding 011](011-statrs-students-t-inverse-cdf.md)).
- Off-grid (scratch scan, seed 6305): 150 Student two-sided tests, sample sizes
  log-uniform in 3..3000. Worst p and confidence-limit errors by df: below 30, 5e-14 and
  1.3e-12; 30-300, 1.6e-12 and 1.2e-11; 300-3000, 1.5e-11 and 1.8e-11; 3000-7000, 3e-12 and
  4.2e-12. SciPy's worst is 2.3e-14 in every band.
- Nearly identical samples give t errors up to 3.9e-4, but a 200-case scan (seed 6304)
  shows SciPy equally affected (conditioning, not counted).
- Gap-map row `scipy.stats.ttest_ind` (inaccurate).
