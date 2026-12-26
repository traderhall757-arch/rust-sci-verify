# 281: statrs Chi::pdf is 0 or NaN far out and loses digits for many degrees of freedom

- **Crate / version:** statrs 0.19.1 (`distribution::Chi::pdf`, `ln_pdf`)
- **Severity:** high (silently wrong: 0, or a wrong number, at ordinary inputs)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** three causes: x from about 37.9 up for 5 to 160 degrees of freedom (digits lost, then 0 from 38.6 on, until the density itself is below 1e-308); a large x (NaN from x = 89 for 160 degrees of freedom, 1,400 for 100, 2e6 for 50, 2e16 for 20); many degrees of freedom at every x: about 5e-13 off at 1,000, 1e-11 at 1e4, 1e-9 at 1e6, 2e-5 at 1e10, no right digit at 1e15, in `ln_pdf` too.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Chi, Continuous};

fn main() {
    let d = |k| Chi::new(k).unwrap();
    println!("{:?}", d(160).pdf(39.0));
    println!("{:?}", d(160).pdf(38.6));
    println!("{:?}", d(160).pdf(100.0));
    println!("{:?}", d(1_000_000).pdf(1000.0));
    println!("{:?}", d(10_000_000_000).pdf(1e5));
    println!("{:?}", d(1_000_000_000_000_000).pdf(31622777.0));
    println!("{:?}", d(10).pdf(3.0)); // fine
}
```

Output:

```text
0.0
1.6910587920855786e-212
NaN
0.5641894888680831
0.564185355753246
7.38905609893065
0.5694228616203705
```

## Expected

| Input | statrs | mpmath (true value) | SciPy 1.18.1 `chi.pdf` |
|---|---|---|---|
| k = 160, x = 39 | 0 | 9.232336746005227e-219 | 9.232336746005974e-219 |
| k = 160, x = 38.6 | 1.6910587920855786e-212 | 9.855324340545186e-213 | 9.855324340546172e-213 |
| k = 160, x = 100 | NaN | 0 (below 1e-324) | 0 |
| k = 1e6, x = 1000 | 0.5641894888680831 | 0.5641894895161669 | 0.5641894888680831 |
| k = 1e10, x = 1e5 | 0.564185355753246 | 0.5641895835383531 | 0.564185355753246 |
| k = 1e15, x = 31622777 | 7.38905609893065 | 0.4814173298814017 | 4.4816890703380645 |
| k = 10, x = 3 | 0.5694228616203705 | 0.5694228616203733 | 0.5694228616203733 |

x^(k-1) e^(-x^2/2) / (2^(k/2-1) Gamma(k/2)). SciPy is wrong for large k in the same way, so there the second opinion is the direct product with mpmath's gamma function (in the tests).

## Notes

- Root cause: `src/distribution/chi.rs`, `pdf`. Up to 160 degrees of freedom it multiplies the power and exp(-x^2/2), which alone is subnormal from x = 37.7 on and 0 from 38.6; far out the power overflows, and inf * 0 is NaN. Above 160, and in `ln_pdf`, it takes the exponential of a sum of large terms (k/2 ln 2, k ln x, x^2/2, ln Gamma(k/2)) that cancel.
- Checklist step 2: `_mp_chi_pdf`, tested in `reference/tests/test_functions.py` against the direct product and the half-normal, Rayleigh and Maxwell densities.
- On `chi_pdf` (new, 469 points) 76 fail (`CHI_PDF`): 16 NaN, 3 zero, 57 off by 2.4e-13 to a factor of 21. SciPy fails at 50.
- x = 0 with one degree of freedom, where statrs answers 0 and the formula sqrt(2/pi), is in the dataset since part 127 (470 points) and is [finding 289](289-statrs-density-at-zero.md) (question 28, answered on 2026-12-26).
- Off-grid (as finding 279, the same seeds): degrees of freedom 10^U(0, 2.3), 10^U(2, 6) and 10^U(6, 15), 12,000 inputs each: `pdf` wrong at 300, 3,630 and 3,728, `ln_pdf` at 42, 1,942 and 4,028.

## Fix

Part 126 (2026-12-26), part 12 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). With t = x^2 / 2 the density is x times that of a gamma variable, in the form of [finding 280](280-statrs-inverse-gamma-pdf.md), with the rounding error of x^2 put back. One degree of freedom has a line of its own. No signature changes.

- **On the data:** all 469 points pass, worst 1.1e-13.
- **Off the grid:** none of the 72,000 values above is wrong; worst 1.4e-13 for `pdf` and 1.9e-15 for `ln_pdf`.
- **Speed:** `pdf` 61 to 77 ns a call instead of 28 to 39 (10 instead of 20 for one degree of freedom), `ln_pdf` 52 to 71 instead of 22.
