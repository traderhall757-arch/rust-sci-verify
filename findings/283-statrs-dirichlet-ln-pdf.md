# 283: statrs Dirichlet::ln_pdf loses digits as the parameters grow

- **Crate / version:** statrs 0.19.1 (`distribution::Dirichlet::ln_pdf`, `pdf`)
- **Severity:** high (silently wrong: 1.4 off in the logarithm, a factor of 4 in the density, at parameters of 1e15; a small inaccuracy up to about 1e6)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** the error grows with the parameters: `pdf` about 1e-11 off for parameters around 1,000, 1.4e-9 at 1e5, 3e-6 at 1e8, 3e-4 at 1e10, half the value at 1e13. Parameters below about 10 are fine.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Dirichlet};

fn main() {
    for a in [10.0, 1e5, 1e10, 1e13, 1e15] {
        let d = Dirichlet::new(vec![a, a]).unwrap();
        let mut x = d.alpha().clone();
        x.fill(0.5);
        println!("{a:e}: ln_pdf {:?}, pdf {:?}", d.ln_pdf(&x), d.pdf(&x));
    }
}
```

Output:

```text
1e1: ln_pdf 1.259579976957525, pdf 3.5239410400390128
1e5: ln_pdf 5.8772437195293605, pdf 356.82437698892113
1e10: ln_pdf 11.63372802734375, pdf 112840.21013398257
1e13: ln_pdf 15.125, pdf 3704281.9786653533
1e15: ln_pdf 16.0, pdf 8886110.520507872
```

## Expected

| Input (both x = 1/2) | statrs | mpmath (true value) | SciPy 1.18.1 `dirichlet` |
|---|---|---|---|
| ln_pdf, alpha = 10, 10 | 1.259579976957525 | 1.2595799769575393 | 1.259579976957541 |
| ln_pdf, 1e5, 1e5 | 5.8772437195293605 | 5.87724372012036 | 5.877243720751721 |
| ln_pdf, 1e10, 1e10 | 11.63372802734375 | 11.633707702592973 | 11.633678436279297 |
| ln_pdf, 1e13, 1e13 | 15.125 | 15.08758534209653 | 14.98046875 |
| ln_pdf, 1e15, 1e15 | 16.0 | 17.39017043509059 | 22.75 |
| pdf, 1e15, 1e15 | 8886110.520507872 | 35682482.32305542 | 7589260554.81557 |

log Gamma(A) - sum log Gamma(alpha_i) + sum (alpha_i - 1) log x_i with A the sum of the alpha_i. SciPy adds up the same terms and is wrong too, so the second opinion is the beta density for two variables and exact fractions for whole parameters (in the tests).

## Notes

- Root cause: `src/distribution/dirichlet.rs`, `ln_pdf`: the formula above, term by term. Each term is about alpha log alpha (3.5e16 at 1e15), the result about log alpha, so the rounding of the terms is all that is left.
- Checklist step 2: `_mp_dirichlet_logpdf`, tested in `reference/tests/test_functions.py` against exact fractions, the beta density and a careful evaluation in doubles, which stays below a tenth of the tolerance.
- On `dirichlet_logpdf` (new, 62 points, 2 to 10 variables) 9 fail (`DIRICHLET_LN_PDF`). SciPy fails at 6.
- Off-grid (as finding 279, the same seeds): 2 to 8 variables with parameters 10^U(-1, 2), 10^U(2, 6), 10^U(6, 13) and mixed, 3,000 inputs each: `pdf` wrong at 441, 2,980, 3,000 and 1,819; `ln_pdf` at 47, 2,955, 3,000 and 2,345.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The density is a multinomial probability up to a factor, and is computed in Loader's form: for each variable the deviance of alpha_i from A x_i, with A and the products in two doubles, and a compensated sum. No signature changes.

- **On the data:** all 62 points pass, worst 7.3e-15.
- **Off the grid:** 6 of the 24,000 values above are beyond the limits, all `pdf`, at most 2.5e-13, for parameters around 1 and a density below 1e-160.
- **Speed:** `ln_pdf` 286 ns a call instead of 71 for 3 variables, 798 instead of 202 for 10.
- **A documentation example changed:** statrs's own example compared `pdf` with 2.222155556222205; the true value is 2.22215555622222, and the example holds the new result, 2.222155556222219.
