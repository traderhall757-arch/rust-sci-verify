# 282: statrs FisherSnedecor::pdf is 0 or NaN from about 70 and 70 degrees of freedom on

- **Crate / version:** statrs 0.19.1 (`distribution::FisherSnedecor::pdf`, `ln_pdf`)
- **Severity:** high (silently wrong: 0 at the center of the distribution, for ordinary degrees of freedom)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** both degrees of freedom from about 68 up (0 or NaN at every x); 1 to 5 in the numerator with 137 to 142 or more in the denominator, 30 with 105; for smaller ones a large x (30 and 5 from x = 1e10, 10 and 5 from 1e20) or one close to 0.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, FisherSnedecor};

fn main() {
    let d = |d1, d2| FisherSnedecor::new(d1, d2).unwrap();
    println!("{:?}", d(80.0, 80.0).pdf(1.0));
    println!("{:?}", d(100.0, 100.0).pdf(1.0));
    println!("{:?}", d(100.0, 100.0).ln_pdf(1.0));
    println!("{:?}", d(5.0, 1000.0).pdf(1.0));
    println!("{:?}", d(5.0, 145.0).pdf(1.0));
    println!("{:?}", d(5.0, 10.0).pdf(1e100));
    println!("{:?}", d(5.0, 10.0).pdf(1.0)); // fine
}
```

Output:

```text
0.0
NaN
NaN
NaN
NaN
NaN
0.4954797834866359
```

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 `f` |
|---|---|---|---|
| pdf, 80 and 80, x = 1 | 0 | 1.7785575754781444 | 1.7785575754781575 |
| pdf, 100 and 100, x = 1 | NaN | 1.989730934679469 | 1.9897309346795113 |
| ln_pdf, 100 and 100, x = 1 | NaN | 0.6879994208910958 | 0.6879994208911171 |
| pdf, 5 and 1000, x = 1 | NaN | 0.6086872799781354 | 0.6086872799779192 |
| pdf, 5 and 145, x = 1 | NaN | 0.5999283004858843 | 0.599928300485881 |
| pdf, 5 and 10, x = 1e100 | NaN | 0 (below 1e-324) | 0 |
| pdf, 5 and 10, x = 1 | 0.4954797834866359 | 0.49547978348663874 | 0.4954797834866395 |

y^(d1/2) (1-y)^(d2/2) / (x B(d1/2, d2/2)) with y = d1 x / (d1 x + d2).

## Notes

- Root cause: `src/distribution/fisher_snedecor.rs`, `pdf`: the square root of (d1 x)^d1 d2^d2 / (d1 x + d2)^(d1 + d2), whose three powers overflow long before the quotient does. `ln_pdf` is the logarithm of the result.
- Checklist step 2: `_mp_f_pdf`, tested in `reference/tests/test_functions.py` against the direct product with mpmath's beta function, the closed form for d1 = 2, the density of T^2 for d1 = 1 and the symmetry 1 / X.
- On `f_pdf` (new, 2,128 points) 1,108 fail (`F_PDF`), 985 of them NaN. SciPy fails at 507, most with 1e5 degrees of freedom and more.
- x = 0 with d1 up to 2, where statrs answers 0 and the formula infinity (d1 < 2) or 1 (d1 = 2), is in the dataset since part 127 (2,155 points) and is [finding 289](289-statrs-density-at-zero.md) (question 28, answered on 2026-12-26).
- Off-grid (as finding 279, the same seeds): degrees of freedom both 10^U(-1, 2.3), 10^U(2, 6), 10^U(6, 15), mixed small and large, and 10^U(-200, 0), 12,000 inputs each: `pdf` wrong at 3,047, 11,893, 12,000, 9,002 and 483; `ln_pdf` at 4,171, 12,000, 12,000, 9,206 and 1,049.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The density is a binomial probability up to a factor, and is computed as `Beta` is since part 9 (Loader 2000), with the distances of the shapes from the means, d1 d2 (x - 1) / (d1 x + d2) / 2, formed in two doubles. No signature changes.

- **On the data:** all 2,128 points pass, worst 7.3e-14.
- **Off the grid:** 1 of the 120,000 values above is beyond 2e-13 (2.3e-13, for `pdf` below 1e-160); `ln_pdf` at most 1.3e-14.
- **Speed:** `pdf` 118 to 189 ns a call instead of 83 to 85.
