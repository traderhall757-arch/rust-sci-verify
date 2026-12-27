# 292: statrs Gumbel ln_pdf is -inf seven scales below the location, where the true value is -1090

- **Crate / version:** statrs 0.19.1 (`distribution::Gumbel::ln_pdf` and `pdf`)
- **Severity:** high (silently wrong: -inf in place of -1089.6 at z = -7 and of -760 at z = 760)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** with z = (x - location) / scale: `ln_pdf` is -inf for z below -6.6 and above 745 and has only a few digits for z from 709 to 745. `pdf` is NaN for z below -709 (true 0) and at x = -inf, and has few digits above z = 709 where a scale far below 1 lifts the density back to a normal number. 10 of 132 points of `reference/data/gumbel_pdf.jsonl` and 40 of 125 points of `reference/data/gumbel_logpdf.jsonl`. The lists are `GUMBEL_PDF` and `GUMBEL_LOGPDF` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Continuous, Gumbel};

fn main() {
    let d = Gumbel::new(0.0, 1.0).unwrap();
    println!("{:?}", d.ln_pdf(-7.0));
    println!("{:?}", d.ln_pdf(740.0));
    println!("{:?}", d.ln_pdf(760.0));
    println!("{:?}", d.pdf(-1000.0));
    let d = Gumbel::new(0.0, 1e-100).unwrap();
    println!("{:?}", d.pdf(7.4e-98));
}
```

This is the program that was run; release and debug mode print the same, the column "statrs" below.

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| `Gumbel::new(0.0, 1.0)`, `ln_pdf(-7.0)` | -inf | -1089.6331584284585 | -1089.6331584284585 |
| `Gumbel::new(0.0, 1.0)`, `ln_pdf(740.0)` | -739.9974206648909 | -740.0 | -740.0 |
| `Gumbel::new(0.0, 1.0)`, `ln_pdf(760.0)` | -inf | -760.0 | -760.0 |
| `Gumbel::new(0.0, 1.0)`, `pdf(-1000.0)` | NaN | 0.0 | 0.0 |
| `Gumbel::new(0.0, 1e-100)`, `pdf(7.4e-98)` | 4.1995579896505957e-222 | 4.1887398800478785e-222 | 4.1995579896505957e-222 |

## Notes

- **Root cause:** `ln_pdf` in `src/distribution/gumbel.rs` takes the logarithm of the product that `pdf` forms, which has underflowed. `pdf` multiplies e^-z and exp(-e^-z), which are infinity and 0 far below the location.
- **Arbiter** (checklist step 2): the logarithm of the density in closed form, and its exponential. `reference/tests/test_functions.py` compares it at every point of the grid with the density as one product in 420 digits, and the slope of the cdf.
- **Off the grid** (step 4; limits 2e-13 for `pdf` and 1e-14 for `ln_pdf`): 1,200 random points with z from -6.7 to 800 and scales 1e-3 to 1e3 (seed 12832): 54 fail for `ln_pdf`, none for `pdf`. 1,200 with scales 1e-180 to 1e150 (12833): 66 and 10.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The factor 1 / scale and the exponent z + e^-z are kept apart, with the rounding error of z (as in finding 042), so `ln_pdf` is the difference of a logarithm and the exponent where the density is no normal number. `pdf` is 0 far below the location and at both infinities. No signature changes. One of statrs's tests changes: `ln_pdf(-5)` with scale 0.1 expected -inf, and expects -5.184705528587072e21.

- **On the data:** every point passes, worst 3.0e-14 for `pdf` and 1.2e-15 for `ln_pdf`.
- **Off the grid:** on the same random points none fails, worst 4.5e-15 and 4.4e-16.
- **Speed:** 40 ns instead of 14 for `pdf`, 51 instead of 21 for `ln_pdf`.
