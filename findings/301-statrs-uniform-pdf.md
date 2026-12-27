# 301: statrs Uniform density is 0 where max - min overflows

- **Crate / version:** statrs 0.19.1 (`distribution::Uniform::pdf` and `ln_pdf`)
- **Severity:** medium (silently wrong, 0 in place of 5e-309 and -inf in place of -709.9, but only with ends beyond 8.9e307)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** `max - min` above the largest double, which takes an end beyond 8.9e307 in size: the interval [-1e308, 1e308] of the dataset. No combination of smaller numbers overflows a difference. 3 of 36 points of `reference/data/uniform_pdf.jsonl` and 3 of 21 points of `reference/data/uniform_logpdf.jsonl`. The lists are `UNIFORM_PDF` and `UNIFORM_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Uniform};

fn main() {
    let d = Uniform::new(-1e+308, 1e+308).unwrap();
    println!("{:?}", d.pdf(3.0));
    println!("{:?}", d.ln_pdf(3.0));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Uniform::new(-1e+308, 1e+308)`, `pdf(3.0)` | 0.0 | 5e-309 | 0.0 |
| `Uniform::new(-1e+308, 1e+308)`, `ln_pdf(3.0)` | -inf | -709.889355822726 | -inf |

## Notes

- **Root cause:** `1.0 / (self.max - self.min)` and `-(self.max - self.min).ln()` in `src/distribution/uniform.rs`. The cdf had the same fault (finding 075).
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random intervals of widths 1e-3 to 1e3 (seed 12832) and 1,200 of 1e-180 to 1e150 (12833): none fails, as the root cause says.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Halves of both ends where the width overflows, as in the cdf. `ln_pdf` adds the rounding error of the width. No signature changes.

- **On the data:** every point passes, every value is the nearest double.
- **Off the grid:** on the same random points none fails, worst 1.6e-16 and 1.3e-16.
- **Speed:** 1.0 ns instead of 0.7 for `pdf`, 1.5 instead of 1.0 for `ln_pdf`.
