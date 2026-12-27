# 296: statrs Triangular density is NaN at the mode where that is the minimum

- **Crate / version:** statrs 0.19.1 (`distribution::Triangular::pdf` and `ln_pdf`)
- **Severity:** medium (NaN where an answer exists; 0 and infinite values only for a width beyond 1e150 or below 1e-150)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** x = mode = minimum, for any width (2 of the points of `triang_pdf` and as many of `triang_logpdf`). The other failing points have a width of 2^-600 or 2^600 (2.4e-181 and 4.1e180), where the product of two lengths leaves the range of `f64`. 22 of 120 points of `reference/data/triang_pdf.jsonl` and 20 of 90 points of `reference/data/triang_logpdf.jsonl`. The lists are `TRIANG_PDF` and `TRIANG_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Triangular};

fn main() {
    let d = Triangular::new(0.0, 5.0, 0.0).unwrap();
    println!("{:?}", d.pdf(0.0));
    println!("{:?}", d.ln_pdf(0.0));
    let d = Triangular::new(-10.0, -6.0, -10.0).unwrap();
    println!("{:?}", d.pdf(-10.0));
    let d = Triangular::new(0.0, 5.0, 0.0).unwrap();
    println!("{:?}", d.pdf(1.0));
    let d = Triangular::new(0.0, 1e+200, 5e+199).unwrap();
    println!("{:?}", d.pdf(1e+199));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Triangular::new(0.0, 5.0, 0.0)`, `pdf(0.0)` | NaN | 0.4 | 0.4 |
| `Triangular::new(0.0, 5.0, 0.0)`, `ln_pdf(0.0)` | NaN | -0.9162907318741551 | -0.916290731874155 |
| `Triangular::new(-10.0, -6.0, -10.0)`, `pdf(-10.0)` | NaN | 0.5 | 0.5 |
| `Triangular::new(0.0, 5.0, 0.0)`, `pdf(1.0)` | 0.32 | 0.32 | 0.32 |
| `Triangular::new(0.0, 1e+200, 5e+199)`, `pdf(1e+199)` | 0.0 | 4.0000000000000005e-201 | 4.000000000000001e-201 |

## Notes

- **Root cause:** `2.0 * (x - a) / ((b - a) * (c - a))` in `src/distribution/triangular.rs` is taken for a <= x <= c, which is 0 / 0 at x = a = c. With the mode at the maximum the same branch is right.
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random triangles with widths 1e-3 to 1e3, a third with the mode at the minimum, x at an end or the mode in three of five (seed 12832): 174 fail, all with x = mode = minimum. 1,200 with widths 1e-180 to 1e150 (12833): 162.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The density is the ratio of two distances, 1 at the mode, over half the width; where the width overflows, of halves. No signature changes.

- **On the data:** every point passes, worst 1.2e-16 for `pdf` and 1.9e-16 for `ln_pdf`.
- **Off the grid:** on the same random points none fails, worst 2.7e-16 and 2.8e-16.
- **Speed:** 6 ns instead of 1.4 for `pdf`, 15 instead of 6 for `ln_pdf`.
