# 284: statrs MultivariateStudent::ln_pdf is infinite for many variables and wrong for many degrees of freedom

- **Crate / version:** statrs 0.19.1 (`distribution::MultivariateStudent::ln_pdf`, `pdf`)
- **Severity:** high (silently wrong: infinity for ordinary variances, and wrong numbers)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** four causes: many variables with small or large variances (54 with variance 1e-6, 81 with 1e-4, 162 with 0.01, 155 with 100), where det Sigma leaves the range of `f64`; many degrees of freedom (`pdf` 7e-12 off at 1e4, 9e-11 at 1e6, 2e-6 at 1e10, a factor of 64 at 1e15); correlations next to 1 for three variables (as finding 211); and x so far out that its square overflows (extreme numbers).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, MultivariateStudent};

/// The log-density of `dim` independent variables with the same scale at 0.
fn at_center(dim: usize, scale: f64, freedom: f64) -> f64 {
    let mut matrix = vec![0.0; dim * dim];
    for i in 0..dim {
        matrix[i * dim + i] = scale;
    }
    let d = MultivariateStudent::new(vec![0.0; dim], matrix, freedom).unwrap();
    d.ln_pdf(d.location())
}

fn main() {
    println!("{:?}", at_center(100, 1e-4, 4.0));
    println!("{:?}", at_center(2, 1.0, 1e6));
    println!("{:?}", at_center(2, 1.0, 1e10));
    println!("{:?}", at_center(2, 1.0, 1e15));
    let d = MultivariateStudent::new(vec![0.0], vec![1.0], 4.0).unwrap();
    let mut x = d.location().clone();
    x.fill(1e160);
    println!("{:?}", d.ln_pdf(&x));
    println!("{:?}", at_center(2, 1.0, 4.0)); // fine
}
```

Output:

```text
inf
-1.8378770664511848
-1.837878179071108
2.316493719239915
-inf
-1.8378770664093422
```

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 `multivariate_t.logpdf` |
|---|---|---|---|
| 100 variables, variance 1e-4, 4 degrees of freedom, at the center | inf | 486.375398834842 | 486.3753988348419 |
| 2 variables, 1e6 | -1.8378770664511848 | -1.8378770664093456 | -1.8378770664511848 |
| 2 variables, 1e10 | -1.837878179071108 | -1.8378770664093456 | -1.837878179071108 |
| 2 variables, 1e15 | 2.316493719239915 | -1.8378770664093456 | 0.3164937192399151 |
| 1 variable, 4, x = 1e160 | -inf | -1839.5831677454485 | -inf |
| 2 variables, 4 | -1.8378770664093422 | -1.8378770664093456 | -1.8378770664093453 |

For two variables at the center the density is 1 / (2 pi) for every number of degrees of freedom. Where SciPy is wrong too, the second opinion is that closed form and the t density for one variable (in the tests).

## Notes

- Root cause: `src/distribution/multivariate_students_t.rs`: the constructor forms the determinant and `pdf_const` from the difference of two `ln_gamma` values and powers of (freedom pi); `ln_pdf` takes the quadratic form from the inverse matrix. Finding 137 noted the determinant.
- Checklist step 2: `_mp_mvt_logpdf` (determinant and quadratic form exactly, as for the normal distribution), tested in `reference/tests/test_functions.py` against mpmath's LU solve and determinant, the t density for one variable, the closed form for two and a careful evaluation in doubles.
- On `multivariate_t_logpdf` (new, 201 points, 4 of them tagged pole) 71 fail (`MVT_LN_PDF`), 10 of them infinite or NaN. SciPy fails at 84.
- Off-grid (as finding 279, the same seeds): 1 to 3 variables with 10^U(-1, 3) degrees of freedom, 4 to 12 with 10^U(0, 6), 1 to 6 with 10^U(5, 15), 1 to 6 with extreme ones, correlations up to 0.9, points up to 1e200 standard deviations out, 3,000 inputs each: `pdf` wrong at 134, 908, 1,825 and 836; `ln_pdf` at 191, 694, 2,059 and 850.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The determinant and the quadratic form come from the Cholesky factor, as for `MultivariateNormal` since part 10 ([finding 137](137-statrs-multivariate-normal-ln-pdf.md)); the ratio of the gamma functions is a product, with the beta function for an odd number of variables (DLMF 5.5.1 and 5.12.1); and the power comes from `ln_1p`. `ln_pdf_const` gives the right constant too. No signature changes.

- **On the data:** all points pass, worst 6.8e-16.
- **Off the grid:** 29 of the 24,000 values above are beyond the limits, all `pdf`, at most 5.9e-13, for a density below 1e-160, where the exponent magnifies the rounding of the solve; `ln_pdf` at most 5.7e-15.
- **Speed:** `ln_pdf` 32 ns a call instead of 35 for 2 variables, 105 instead of 70 for 10, 1.26 us instead of 6.9 for 100.
- **A documentation example changed:** statrs's own example compared `pdf` with 0.04715702017537655; the true value is 0.0471570201753764, and the example holds the new result, 0.047157020175376395.
