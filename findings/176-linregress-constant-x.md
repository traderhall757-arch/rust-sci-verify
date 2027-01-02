# 176: linregress returns a slope and a p-value when every x is the same

- **Crate / version:** linregress 0.5.4 (`FormulaRegressionBuilder::fit`)
- **Severity:** high (silently wrong: a finite slope, often "significant", where none is defined)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** every sample with a constant x (0 / 0 in the slope), at every constant tested (0 was not).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add linregress@=0.5.4
use linregress::{FormulaRegressionBuilder, RegressionDataBuilder};
fn main() {
    for (x, y) in [(vec![2.0; 5], vec![1.0, 3.0, 2.0, 5.0, 4.0]), (vec![0.1; 4], vec![1.0, 1.1, 1.0, 1.1])] {
        let data = RegressionDataBuilder::new().build_from(vec![("Y", y), ("X", x.clone())]).unwrap();
        let m = FormulaRegressionBuilder::new().data(&data).formula("Y ~ X").fit().unwrap();
        println!("x = {x:?}: params {:?}, p {:?}", m.parameters(), m.p_values());
    }
}
```

Output (intercept first, then slope):

```text
x = [2.0, 2.0, 2.0, 2.0, 2.0]: params [0.5999999999999996, 1.2000000000000002], p [0.034896984510150844, 0.03489698451015083]
x = [0.1, 0.1, 0.1, 0.1]: params [1.03960396039604, 0.10396039603960402], p [4.57036081407896e-5, 4.57036081407896e-5]
```

## Expected

| Input | Crate (slope, p) | True value | SciPy `linregress` |
|---|---|---|---|
| x = 2 five times | 1.2000000000000002, 0.0349 | undefined (0 / 0) | ValueError "all x values are identical" |
| x = 0.1 four times | 0.10396039603960402, 4.6e-5 | undefined (0 / 0) | ValueError "all x values are identical" |

The rule is the one for poles in `docs/conventions.md`: where a function is undefined, NaN, an infinity or an
error is accepted, a finite value is crate wrong.

## Notes

- Root cause: `src/lib.rs:1116` uses the pseudo-inverse, which for the rank-1 matrix [1, x] returns the
  smallest of the infinitely many fits (here 0.6 + 1.2 x, one of all lines through the mean of y at
  x = 2). `src/lib.rs:902` computes the rank but only uses it for the degrees of freedom, so nothing
  tells the caller. The p-value tests whether the mean of y is 0, not whether y depends on x.
- Checklist step 2 (part 97): `_mp_linregress` in `reference/rsv_reference/functions.py`, tested in
  `reference/tests/test_functions.py` against the uncentred normal equations and the residuals one by
  one, the null density of r and Student's t for the p-value, and a plain double evaluation that stays
  inside the tolerance at every scale and offset.
- On `linregress` both constant samples fail (tagged pole by `_linregress_tags`, which compares the values
  exactly); list `CONSTANT` in `crates/check-linregress/src/expected.rs`. The severity follows findings
  003, 018 and 170 (finite values at poles).
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9704)`): 400 samples of n = 4 to 40 with x
  constant, c uniform in (-10, 10): all 400 give finite results, 284 of them with a slope p-value below 0.05. scirs2-stats
  0.6.6 returns an error in all 400.
- Gap-map row `scipy.stats.linregress`.
- Nothing was sent to the crate's authors.

## Fix

Milestone 14, part 134 (2027-01-02): [the linregress patch](../fixes/linregress/0001-Fit-in-twice-the-working-precision-at-every-size-and.patch), held, not submitted (rule 8).
A regressor that is the same for every observation, beside an intercept, is an error now, `Error::ModelFittingError`: any slope fits as well as any other. Fixed in full ([reports/linregress-fix-0.1.0.md](../reports/linregress-fix-0.1.0.md)): both points give the error. Regressors that depend on each other in another way
still get the solution with the smallest parameters, because upstream's documentation and tests use it.
