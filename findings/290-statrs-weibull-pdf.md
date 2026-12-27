# 290: statrs Weibull density is 0, NaN or infinite for ordinary parameters once a power leaves the range of f64

- **Crate / version:** statrs 0.19.1 (`distribution::Weibull::pdf` and `ln_pdf`)
- **Severity:** high (silently wrong: 0 where the density is 0.038, -inf where its logarithm is -3.3; NaN for larger shapes)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** every x once `scale^-shape` or `x^shape` is beyond the largest double or below the smallest: a scale of 1000 from shape 103 on, of 20 from 237 on, of 1e-3 from 103 on, of 1e-62 from 5 on. Below that the density is right, except for a few last digits next to the smallest normal number. 160 of 701 points of `reference/data/weibull_pdf.jsonl` and 137 of 610 points of `reference/data/weibull_logpdf.jsonl`. The lists are `WEIBULL_PDF` and `WEIBULL_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Weibull};

fn main() {
    let d = Weibull::new(103.0, 1000.0).unwrap();
    println!("{:?}", d.pdf(1000.0));
    println!("{:?}", d.ln_pdf(1000.0));
    let d = Weibull::new(110.0, 1000.0).unwrap();
    println!("{:?}", d.pdf(1000.0));
    let d = Weibull::new(300.0, 20.0).unwrap();
    println!("{:?}", d.pdf(19.9));
    println!("{:?}", d.ln_pdf(19.9));
    let d = Weibull::new(5.0, 1e-62).unwrap();
    println!("{:?}", d.pdf(1e-62));
    let d = Weibull::new(100.0, 0.001).unwrap();
    println!("{:?}", d.pdf(0.001));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Weibull::new(103.0, 1000.0)`, `pdf(1000.0)` | 0.0 | 0.03789158244065856 | 0.03789158244065856 |
| `Weibull::new(103.0, 1000.0)`, `ln_pdf(1000.0)` | -inf | -3.2730262907525014 | -3.273026290752501 |
| `Weibull::new(110.0, 1000.0)`, `pdf(1000.0)` | NaN | 0.04046673852885865 | 0.04046673852885865 |
| `Weibull::new(300.0, 20.0)`, `pdf(19.9)` | NaN | 2.683194322180127 | 2.6831943221800993 |
| `Weibull::new(300.0, 20.0)`, `ln_pdf(19.9)` | NaN | 0.9870079960217059 | 0.9870079960216955 |
| `Weibull::new(5.0, 1e-62)`, `pdf(1e-62)` | 0.0 | 1.8393972058572116e+62 | 1.8393972058572116e+62 |
| `Weibull::new(100.0, 0.001)`, `pdf(0.001)` | 36787.94411714424 | 36787.94411714423 | 36787.94411714424 |

## Notes

- **Root cause:** `scale_pow_shape_inv`, formed by `new` as `scale.powf(-shape)`, is multiplied by `x.powf(shape)` in `src/distribution/weibull.rs`. The quotient (x / scale)^shape is an ordinary number where both factors are 0 or infinite: 0 times infinity is NaN, and infinity gives e^-inf = 0.
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random points with shapes 0.01 to 100 and scales 1e-3 to 1e3 (seed 12832): 3 fail for `pdf` and 2 for `ln_pdf`. 1,200 with shapes up to 1,000 and scales 1e-180 to 1e150 (12833): 342 and 303.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The density is shape / x (x / scale)^shape exp(-(x / scale)^shape). The power comes from the quotient with its rounding error, as in the cdf (finding 037), and from fourth roots of the factors where one of them leaves the range. `ln_pdf` is its logarithm, or the sum of the logarithms where the density is no normal number. No signature changes.

- **On the data:** every point passes, worst 5.4e-14 for `pdf` and 4.8e-15 for `ln_pdf`.
- **Off the grid:** on the same random points none fails, worst 5.6e-14 and 5.1e-15.
- **Speed:** 42 ns instead of 23 for `pdf`, 52 instead of 19 for `ln_pdf`.
