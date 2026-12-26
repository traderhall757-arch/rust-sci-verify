# 280: statrs InverseGamma::pdf and ln_pdf overflow for large shapes and small x

- **Crate / version:** statrs 0.19.1 (`distribution::InverseGamma::pdf`, `ln_pdf`)
- **Severity:** high (silently wrong: infinity, for ordinary shapes and x at the center of the distribution)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** shapes above about 137 for x around the mode, all shapes above 171, and small x for smaller shapes (x below 1.3e-3 for shape 50 or 100, below 1e-28 for shape 10), where a power and an exponential leave the range one by one. `ln_pdf` is the logarithm of the same product, and wrong with it.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, InverseGamma};

fn main() {
    let d = |shape, rate| InverseGamma::new(shape, rate).unwrap();
    println!("{:?}", d(150.0, 1.0).pdf(1.0 / 150.0));
    println!("{:?}", d(180.0, 180.0).pdf(1.0));
    println!("{:?}", d(180.0, 180.0).ln_pdf(1.0));
    println!("{:?}", d(1e4, 1e4).pdf(1.0));
    println!("{:?}", d(110.0, 1.0).pdf(0.001));
    println!("{:?}", d(3.0, 1.0).pdf(1e-110));
    println!("{:?}", d(50.0, 50.0).pdf(1.0)); // fine
}
```

Output:

```text
inf
NaN
NaN
NaN
NaN
NaN
2.8162503162592385
```

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 `invgamma` |
|---|---|---|---|
| pdf, shape 150, rate 1, x = 1/150 | inf | 732.4967127788224 | 732.4967127788265 |
| pdf, shape 180, rate 180, x = 1 | NaN | 5.349894974356185 | 5.349894974355751 |
| ln_pdf, shape 180, rate 180, x = 1 | NaN | 1.6770769297537647 | 1.6770769297536834 |
| pdf, shape 1e4, rate 1e4, x = 1 | NaN | 39.89389558962826 | 39.89389558944835 |
| pdf, shape 110, rate 1, x = 0.001 | NaN | 3.5155488501804505e-278 | 3.5155488501805464e-278 |
| pdf, shape 3, rate 1, x = 1e-110 | NaN | 0 (below 1e-324) | 0 |
| pdf, shape 50, rate 50, x = 1 | 2.8162503162592385 | 2.8162503162595414 | 2.816250316259545 |

rate^a x^(-a-1) e^(-rate/x) / Gamma(a). SciPy adds up logarithms: right to 5e-12 here, within 2e-13 up to shapes of about 1,000.

## Notes

- Root cause: `src/distribution/inverse_gamma.rs`, `pdf`: `self.rate.powf(self.shape) * x.powf(-self.shape - 1.0) * (-self.rate / x).exp() / gamma::gamma(self.shape)`. The power of x overflows, the gamma function does from 171.6 on, and inf / inf or inf * 0 is NaN. `ln_pdf` is `self.pdf(x).ln()`.
- Checklist step 2: `_mp_invgamma_pdf`, tested in `reference/tests/test_functions.py` against the direct product with mpmath's own gamma function and the slope of the cdf.
- On `invgamma_pdf` (new, 852 points, rate 1) 312 fail (`INVGAMMA_PDF`): 249 NaN, 45 infinite, 18 zero. SciPy fails at 72.
- Off-grid (as finding 279, the same seeds): `pdf` and `ln_pdf` with shapes 10^U(-1, 2.3), 10^U(2, 6), 10^U(6, 15) and 10^U(-300, 0), rates from 1e-140 to 1e140, 12,000 inputs each: `pdf` wrong at 2,283, 10,547, 10,887 and 1; `ln_pdf` at 2,878, 11,897, 12,000 and 3,008.
- [Finding 025](025-statrs-inverse-gamma-inverse-cdf.md) had met the overflow through the quantile, which called this density.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). With t = rate / x the density is that of a gamma variable, divided by x: Loader's saddle-point form (2000), in which nothing overflows and no large terms cancel, with the rounding error of the division put back (`internal::gamma_power_split`, shared with `Chi`). No signature changes.

- **On the data:** all 852 points pass, worst 6.6e-14.
- **Off the grid:** none of the 95,780 values above is wrong; worst 1.5e-13 for `pdf` and 4.2e-15 for `ln_pdf`.
- **Speed:** `pdf` 67 to 83 ns a call instead of 45, `ln_pdf` 71 to 89 instead of 53.
