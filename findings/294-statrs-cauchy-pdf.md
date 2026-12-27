# 294: statrs Cauchy density is 0 and its logarithm -inf beyond 1e154 scales from the location

- **Crate / version:** statrs 0.19.1 (`distribution::Cauchy::pdf` and `ln_pdf`)
- **Severity:** high (silently wrong: 0 where the density is 3e-221, -inf where its logarithm is -508)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** |x - location| above 1.3e154 times the scale. With a scale of 1 that takes x beyond 1e150, but a scale of 1e-100 and x = 1e60 are enough, so the fault is graded as one of ordinary numbers. On the dataset only extreme numbers show it. 6 of 146 points of `reference/data/cauchy_pdf.jsonl` and 24 of 146 points of `reference/data/cauchy_logpdf.jsonl`. The lists are `CAUCHY_PDF` and `CAUCHY_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Cauchy};

fn main() {
    let d = Cauchy::new(0.0, 1e-100).unwrap();
    println!("{:?}", d.pdf(1e+60));
    println!("{:?}", d.ln_pdf(1e+60));
    let d = Cauchy::new(0.0, 1.0).unwrap();
    println!("{:?}", d.ln_pdf(1e+155));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Cauchy::new(0.0, 1e-100)`, `pdf(1e+60)` | 0.0 | 3.183098861837907e-221 | 0.0 |
| `Cauchy::new(0.0, 1e-100)`, `ln_pdf(1e+60)` | -inf | -507.71345034453947 | -507.71345034453947 |
| `Cauchy::new(0.0, 1.0)`, `ln_pdf(1e+155)` | -inf | -714.9461087140036 | -714.9461087140036 |

## Notes

- **Root cause:** `((x - location) / scale)` is squared in `src/distribution/cauchy.rs` and overflows; the density falls only as the first power of the scale times the inverse square of the distance.
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random points up to 1e8 scales out (seed 12832): none fails. 1,200 up to 1e200 scales out, scales 1e-180 to 1e150 (12833): 72 fail for `pdf` and 326 for `ln_pdf`.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The old formula stays where it is in range. Elsewhere the density is scale / h / h / pi with h = hypot(scale, x - location), and `ln_pdf` the sum of the logarithms of these factors. No signature changes.

- **On the data:** every point passes, worst 2.1e-16 for `pdf` and 4.7e-16 for `ln_pdf`.
- **Off the grid:** on the same random points none fails, worst 4.3e-16 and 4.8e-16.
- **Speed:** `pdf` as before (2.4 ns), `ln_pdf` 8 ns instead of 7.
