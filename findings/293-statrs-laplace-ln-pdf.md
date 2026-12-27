# 293: statrs Laplace ln_pdf is -inf beyond 745 scales from the location

- **Crate / version:** statrs 0.19.1 (`distribution::Laplace::ln_pdf` and `pdf`)
- **Severity:** high (silently wrong: -inf in place of -760.7)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** with z = |x - location| / scale: `ln_pdf` is -inf for z above 745 and has only a few digits from 709 on. `pdf` has few digits above z = 709 where a scale far below 1 lifts the density back to a normal number (0.26% off at z = 740 with scale 1e-100). 6 of 162 points of `reference/data/laplace_pdf.jsonl` and 52 of 162 points of `reference/data/laplace_logpdf.jsonl`. The lists are `LAPLACE_PDF` and `LAPLACE_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Laplace};

fn main() {
    let d = Laplace::new(0.0, 1.0).unwrap();
    println!("{:?}", d.ln_pdf(740.0));
    println!("{:?}", d.ln_pdf(760.0));
    println!("{:?}", d.ln_pdf(10000000000.0));
    let d = Laplace::new(0.0, 1e-100).unwrap();
    println!("{:?}", d.pdf(7.4e-98));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Laplace::new(0.0, 1.0)`, `ln_pdf(740.0)` | -740.7024023030979 | -740.6931471805599 | -740.7024023030979 |
| `Laplace::new(0.0, 1.0)`, `ln_pdf(760.0)` | -inf | -760.6931471805599 | -inf |
| `Laplace::new(0.0, 1.0)`, `ln_pdf(10000000000.0)` | -inf | -10000000000.693148 | -inf |
| `Laplace::new(0.0, 1e-100)`, `pdf(7.4e-98)` | 2.0997789948252978e-222 | 2.0943699400239393e-222 | 2.0750757125332355e-222 |

## Notes

- **Root cause:** `ln_pdf` in `src/distribution/laplace.rs` takes the logarithm of the density, which has underflowed. SciPy 1.18.1 does the same and fails at 48 points of `laplace_logpdf`.
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random points with z up to 800 and scales 1e-3 to 1e3 (seed 12832): 62 fail for `ln_pdf`, none for `pdf`. 1,200 with scales 1e-180 to 1e150 (12833): 79 and 14.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The factor 1 / (2 scale) and the exponent z are kept apart, with the rounding error of z (as in finding 044), so `ln_pdf` is the difference of a logarithm and the exponent where the density is no normal number. No signature changes.

- **On the data:** every point passes, worst 2.3e-16 for `pdf` and 1.9e-16 for `ln_pdf`.
- **Off the grid:** on the same random points none fails, worst 3.3e-16 and 2.3e-16.
- **Speed:** 19 ns instead of 6 for `pdf`, 26 instead of 14 for `ln_pdf`.
