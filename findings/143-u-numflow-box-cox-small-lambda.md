# 143: u-numflow box_cox returns ln y for |lambda| < 1e-10, up to 3.6e-8 off

- **Crate / version:** u-numflow 0.17.0 (`transforms::box_cox`)
- **Severity:** low (documented in the crate; at most about 3.6e-8 relative, only for nonzero |lambda| below 1e-10; SciPy 1.18.1 is accurate there)
- **Status:** approved (Claude, checklist complete, 2026-12-24; draft since part 72, 2026-12-12, when the owner overruled the pass of part 63d: "Overrule all three")
- **Affected inputs:** 0 < |lambda| < 1e-10 with y away from 1. The relative error is about |lambda ln y| / 2, so above 1e-13 once |ln y| is above about 2e-13 / |lambda|; the largest is 3.55e-8 at y near the largest double and |lambda| just below 1e-10. Every lambda of 1e-10 or more in magnitude is within 1e-13, and lambda = 0 (the exact logarithm) is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add u-numflow@=0.17.0
use u_numflow::transforms::box_cox;
fn main() {
    let y = [1.7e308, 1e100, 2.0];
    for lambda in [-9.99e-11_f64, 5e-11, 1e-11, 1.0001e-10] {
        let t = box_cox(&y, lambda).unwrap();
        println!("lambda {lambda:e}: {:.17e} {:.17e} {:.17e}", t[0], t[1], t[2]);
    }
}
```

Output:

```text
lambda -9.99e-11: 7.09726836893228210e2 2.30258509299404579e2 6.93147180559945286e-1
lambda 5e-11: 7.09726836893228210e2 2.30258509299404579e2 6.93147180559945286e-1
lambda 1e-11: 7.09726836893228210e2 2.30258509299404579e2 6.93147180559945286e-1
lambda 1.0001e-10: 7.09726862081356444e2 2.30258511950618754e2 6.93147180583970290e-1
```

## Expected

The Box-Cox transform (y^lambda - 1) / lambda = expm1(lambda ln y) / lambda.

| lambda, y | Crate | mpmath (true value) | SciPy `boxcox` |
|---|---|---|---|
| -9.99e-11, 1.7e308 | 709.72683689322821 | 709.7268117328053 | 709.7268117328053 |
| -9.99e-11, 1e100 | 230.25850929940458 | 230.25850665110647 | 230.2585066511065 |
| 5e-11, 1.7e308 | 709.72683689322821 | 709.726849486033 | 709.7268494860328 |
| 1e-11, 1e100 | 230.25850929940458 | 230.25850956449946 | 230.25850956449952 |
| 1e-11, 2 | 0.69314718055994529 | 0.6931471805623476 | 0.6931471805623476 |
| 1.0001e-10, 1.7e308 | 709.72686208135644 | 709.7268620813566 | 709.7268620813564 |

Relative errors: 3.5e-8, 1.2e-8, 1.8e-8, 1.2e-9, 3.5e-12, and 1.6e-16 on the last row
(above the switch, which is right). mpmath at 50 and 100 digits; the power series
sum_k lambda^k (ln y)^(k+1) / (k+1)! agrees to 40 digits at every row, and SciPy agrees
within two ulps.

## Notes

- Root cause: `src/transforms.rs:124` returns `v.ln()` when `lambda.abs() < 1e-10`; the
  doc comment (line 98) states this switch. The next term of the series,
  lambda (ln y)^2 / 2, is dropped, which is a relative error of about |lambda ln y| / 2.
  The `expm1` branch the crate uses above the switch is accurate below it as well; SciPy
  switches to the logarithm only for |lambda| < 1e-19.
- Part 63 counted the row as a pass because the switch is documented. The owner overruled
  that in part 72: a documented inaccuracy is still counted, as for draft finding 135
  (`docs/judgment-calls-review.md`).
- The lambda estimate (`estimate_lambda`) is not part of this finding: its golden-section
  search stops at the documented 1e-6 bracket, and every error seen (at most 2e-7
  absolute, 1.6e-6 relative, on seven datasets) is within that, so it keeps its pass. Its
  profile log-likelihood uses the same switch, which matters only if the search lands
  within 1e-10 of 0.
- Off-grid (part 72 scratch scan): numpy `default_rng(7203)`, 300 points with y
  log-uniform in [1e-300, 1e300] and |lambda| log-uniform in [1e-13, 1e-10], plus 63
  fixed points (y from 1e-300 to 1.7e308, lambda from 1e-12 to 1.5); run through
  u-numflow itself. 327 of the 328 points with |lambda| < 1e-10 are beyond 1e-13 (worst
  3.55e-8, as |lambda ln y| / 2 predicts); all others are within it. SciPy's worst is
  1.55e-14. One fixed point (lambda -1.5, y 1e-300) is the crate's documented overflow
  error.
- Gap-map row `scipy.stats.boxcox` (`docs/gap-map/spot-checks.csv`).
- Checklist step 2 (part 109): `_mp_boxcox` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against the power
  series and, for larger |lambda ln y|, against y^lambda at 420 digits. On the dataset `boxcox` the crate fails 20 of 116 points, lambda = +-1e-13, 1e-12, 1e-11, 5e-11 and
  9.99e-11 for ordinary and for very large and small y; near y = 1 the lost term is too small to matter. List `BOXCOX` in `crates/check-u-numflow/src/expected.rs`. Every other lambda is right, up to the largest double.
- Off-grid again (part 109, scratch scan, not committed; numpy `default_rng(10905)`): 1,500 values y from 0.01 to 1e4 with |lambda| from 1e-13 to 1e-10: 1,439 wrong,
  worst 4.4e-10; 6,000 values with |lambda| from 1e-10 to 3, y from 1e-300 to 1e300: none wrong, worst 3.7e-14 (SciPy the same).
- The estimate of lambda is not judged by a dataset: question 15 in `docs/status.md`.
- xsf 0.7.0 `boxcox` (one value at a time, in `check-xsf`) is right at every point of the dataset.

## Fix

Milestone 14, part 134 (2027-01-02): [the u-numflow patch](../fixes/u-numflow/0001-Fix-skewness-kurtosis-and-the-Box-Cox-transform-for-.patch), held, not submitted (rule 8).
`box_cox` and `estimate_lambda` take the logarithm only below 1e-25, where the next term of the series is lost in rounding for every y. Fixed in full: checked as `u_numflow_fix::transforms::box_cox` ([reports/u-numflow-fix-0.1.0.md](../reports/u-numflow-fix-0.1.0.md)), all 116 points pass (20 failed), worst 3.1e-14. Off-grid (scratch scan, numpy `default_rng(13404)`, reference mpmath with 60 digits):
of 1,924 points with |lambda| below 1e-9 the release fails 432, the patched crate none; of the others none fails in either. The time is the same. `inverse_box_cox` had a fault of its own, finding 341.
