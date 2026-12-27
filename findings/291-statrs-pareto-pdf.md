# 291: statrs Pareto density is 0, NaN or infinite for ordinary parameters once a power leaves the range of f64

- **Crate / version:** statrs 0.19.1 (`distribution::Pareto::pdf` and `ln_pdf`)
- **Severity:** high (silently wrong: 0 where the density is 0.102, infinite where it is 107000; NaN for larger shapes)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** `pdf` once `scale^shape` or `x^(shape + 1)` leaves the range of `f64`: a scale of 1000 from shape 102 on, of 10 from 307 on, of 1e-3 from 102 on (wrong digits first, infinite from 107 on), and any scale far out. `ln_pdf` only next to its zero, where it loses digits (6e-11 at x = 10.0001 with scale 10 and shape 10). 130 of 512 points of `reference/data/pareto_pdf.jsonl` and 2 of 466 points of `reference/data/pareto_logpdf.jsonl`. The lists are `PARETO_PDF` and `PARETO_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Pareto};

fn main() {
    let d = Pareto::new(1000.0, 102.0).unwrap();
    println!("{:?}", d.pdf(1000.0));
    let d = Pareto::new(0.001, 107.0).unwrap();
    println!("{:?}", d.pdf(0.001));
    let d = Pareto::new(10.0, 400.0).unwrap();
    println!("{:?}", d.pdf(10.0));
    let d = Pareto::new(10.0, 100.0).unwrap();
    println!("{:?}", d.pdf(10000.0));
    let d = Pareto::new(1.0, 1.0).unwrap();
    println!("{:?}", d.ln_pdf(1.00001));
    let d = Pareto::new(10.0, 10.0).unwrap();
    println!("{:?}", d.ln_pdf(10.0001));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Pareto::new(1000.0, 102.0)`, `pdf(1000.0)` | 0.0 | 0.102 | 0.102 |
| `Pareto::new(0.001, 107.0)`, `pdf(0.001)` | inf | 107000.0 | 107000.0 |
| `Pareto::new(10.0, 400.0)`, `pdf(10.0)` | NaN | 40.0 | 40.0 |
| `Pareto::new(10.0, 100.0)`, `pdf(10000.0)` | 0.0 | 1e-302 | 9.999999999999998e-303 |
| `Pareto::new(1.0, 1.0)`, `ln_pdf(1.00001)` | -1.9999900000797683e-5 | -1.9999900000797683e-05 | -1.9999900000769717e-05 |
| `Pareto::new(10.0, 10.0)`, `ln_pdf(10.0001)` | -0.00010999944999667832 | -0.00010999945000341028 | -0.00010999945000467193 |

## Notes

- **Root cause:** `(shape * scale.powf(shape)) / x.powf(shape + 1.0)` in `src/distribution/pareto.rs`, and in `ln_pdf` the difference of `shape * scale.ln()` and `(shape + 1.0) * x.ln()`, two large terms that cancel.
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random points with shapes 0.1 to 1,000 and scales 1e-3 to 1e3 (seed 12832): 89 fail for `pdf` and 32 for `ln_pdf` (limit 1e-14 there, worst 6.9e-13). 1,200 with scales 1e-180 to 1e150 (12833): 395 and 97.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The density is shape / x (scale / x)^shape, with the power from the quotient and its rounding error, as in the sf (finding 040), and fourth roots where a factor leaves the range. `ln_pdf` is its logarithm, or the sum of the logarithms where the density is no normal number. No signature changes.

- **On the data:** every point passes, worst 2.3e-14 for `pdf` and 2.3e-16 for `ln_pdf`.
- **Off the grid:** on the same random points none fails, worst 3.9e-14 and 2.6e-16.
- **Speed:** 37 ns instead of 14 for `pdf`, 47 instead of 5 for `ln_pdf`.
