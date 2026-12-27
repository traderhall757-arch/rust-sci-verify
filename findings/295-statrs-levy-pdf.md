# 295: statrs Levy density loses its digits, or is 0 or NaN, close above the location

- **Crate / version:** statrs 0.19.1 (`distribution::Levy::pdf` and `ln_pdf`)
- **Severity:** high (silently wrong: 0 where the density is 1e-215 with a scale of 1e-100; a small inaccuracy, up to 9e-9, for scales near 1; NaN at 1e-300)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** `pdf` where c / (2 (x - mu)) is above 700 or so, and next to a location that is not 0, where the rounding error of x - mu grows with that quotient (2.3e-13 at x = -9.99982 for mu = -10, c = 0.25). It is NaN where (x - mu)^1.5 underflows too, and `ln_pdf` loses digits next to its zero (1.8e-14 at worst, one point of the dataset). 8 of 120 points of `reference/data/levy_pdf.jsonl` and 1 of 107 points of `reference/data/levy_logpdf.jsonl`. The lists are `LEVY_PDF` and `LEVY_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Levy};

fn main() {
    let d = Levy::new(0.0, 1e-100).unwrap();
    println!("{:?}", d.pdf(6.8e-104));
    let d = Levy::new(-10.0, 0.25).unwrap();
    println!("{:?}", d.pdf(-9.99982));
    println!("{:?}", d.pdf(-9.9998));
    let d = Levy::new(0.0, 1.0).unwrap();
    println!("{:?}", d.pdf(1e-300));
    println!("{:?}", d.ln_pdf(1e-300));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Levy::new(0.0, 1e-100)`, `pdf(6.8e-104)` | 0.0 | 1.0422426154486596e-215 | 1.0421949190443174e-215 |
| `Levy::new(-10.0, 0.25)`, `pdf(-9.99982)` | 2.1065952587518e-297 | 2.1065952587517172e-297 | 2.1065952587518e-297 |
| `Levy::new(-10.0, 0.25)`, `pdf(-9.9998)` | 2.5958756610026774e-267 | 2.595875661002825e-267 | 2.5958756610026778e-267 |
| `Levy::new(0.0, 1.0)`, `pdf(1e-300)` | NaN | 0.0 | nan |
| `Levy::new(0.0, 1.0)`, `ln_pdf(1e-300)` | -4.9999999999999995e299 | -4.9999999999999995e+299 | nan |

## Notes

- **Root cause:** `(-((0.5 * self.c) / diff)).exp() / diff.powf(1.5)` in `src/distribution/levy.rs`: the exponential has the rounding error of its argument times that argument, and is subnormal or 0 before the division.
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random points with exponents up to 800 and scales 1e-3 to 1e3 (seed 12832): 20 fail for `pdf`, worst 9.0e-9, none for `ln_pdf`. 1,200 with scales 1e-180 to 1e150 (12833): 28 and 1.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The factor and the exponent c / (2 (x - mu)) are kept apart, with the rounding errors of the difference and the quotient (as in finding 048). No signature changes.

- **On the data:** every point passes, worst 4.8e-16 for `pdf` and 4.2e-16 for `ln_pdf`.
- **Off the grid:** on the same random points none fails, worst 5.1e-16 and 2.6e-16.
- **Speed:** 31 ns instead of 18 for `pdf`, 39 instead of 5 for `ln_pdf`.
