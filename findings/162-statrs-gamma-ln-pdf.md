# 162: statrs Gamma::pdf loses digits as the shape grows, all of them from about 1e14

- **Crate / version:** statrs 0.19.1 (`Gamma::pdf` for shapes above 160, through `Gamma::ln_pdf`; `ChiSquared::pdf` for df above 320 and `Erlang::pdf`, which call it)
- **Severity:** high (silently wrong: 9.5e-6 off at shape 1e10, 100% at 1e15); below shape 1e8 only an inaccuracy of at most 5e-7
- **Status:** approved (Claude, checklist complete, 2026-12-23). Fixed in `crates/statrs-fix` by patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 122, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** every shape a above 160, with an error of roughly a log(a) 2^-53. Near the mean the scans below give up to 1.4e-12 for a up to 1e3, 2.2e-10 up to 1e5, 4.7e-8 up to 1e7, 4.2e-6 up to 1e9, 5e-4 up to 1e11, 7% up to 1e13 and any value above 1e14.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{ChiSquared, Continuous, Gamma};
fn main() {
    for a in [1e3, 1e4, 1e6, 1e8, 1e10] {
        println!("Gamma({a:e}, 1).pdf({a:e}) = {:e}", Gamma::new(a, 1.0).unwrap().pdf(a));
    }
    println!("ChiSquared(1e6).pdf(1e6) = {:e}", ChiSquared::new(1e6).unwrap().pdf(1e6));
}
```

Output:

```text
Gamma(1e3, 1).pdf(1e3) = 1.261461134870819e-2
Gamma(1e4, 1).pdf(1e4) = 3.989389558963281e-3
Gamma(1e6, 1).pdf(1e6) = 3.989422468833316e-4
Gamma(1e8, 1).pdf(1e8) = 3.989423782860418e-5
Gamma(1e10, 1).pdf(1e10) = 3.989461701587044e-6
ChiSquared(1e6).pdf(1e6) = 2.820947446848882e-4
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| gamma a = x = 1e3 | 0.01261461134870819 | 0.012614611348721499 | 0.012614611348719664 |
| gamma a = x = 1e4 | 0.003989389558963281 | 0.003989389558962826 | 0.003989389559021335 (also wrong) |
| gamma a = x = 1e6 | 3.989422468833316e-4 | 3.9894224715624404e-4 | 3.989422468833316e-4 (also wrong) |
| gamma a = x = 1e8 | 3.989423782860418e-5 | 3.989422800689808e-05 | 3.989422831707782e-05 (also wrong) |
| gamma a = x = 1e10 | 3.989461701587044e-6 | 3.989422803981082e-06 | 3.989461701587044e-06 (also wrong) |
| chi2 df = x = 1e6 | 2.820947446848882e-4 | 2.820947447580834e-4 | 2.820947445535276e-4 (also wrong) |

SciPy 1.18.1 forms the same sum, so the second opinions are the direct product x^(a - 1) e^-x /
Gamma(a) with mpmath's gamma function at 80 digits, and Loader's saddle-point form in plain
doubles, which stays within 2e-13 of mpmath at every shape of the dataset, 1e15 included (both
in `reference/tests/test_functions.py`).

## Fix

Part 122 (2026-12-26), patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)), the same change as for finding 082: Loader's form has no terms larger than the logarithm of the density needs, and the rounding error of `rate * x`, which the density magnifies by up to the
square root of the shape, is carried along. `ln_pdf` has the same form.

- **Datasets:** all 81 points of `gamma_pdf`, 94 of `chi2_pdf` and 76 of `Erlang` pass.
- **Off the grid** (finding 082, "Fix"): for shapes from 160 to 1.8e308 the worst error is 9.6e-15 at rate 1, and with rates from 1e-5 to 1e5 it is 9.3e-14 from shape 1 to 1e17; shapes above 1e16 are within 5e-16.

## Notes

- Root cause: `src/distribution/gamma.rs:398-400` (`ln_pdf`) adds `(shape - 1.0) * x.ln()`,
  `- rate * x` and `- ln_gamma(shape)`. Each is of size a log(a) and is rounded, while the sum is
  about -log(a) / 2 near the mean; the lost digits then go through `exp` (`gamma.rs:365`). The
  same pattern as findings 065 (Poisson `pmf`) and 164 (`Beta::pdf`).
- scirs2-stats `Gamma::pdf` forms the exponent in double-double arithmetic and is right at all
  these points (finding 168 is a separate edge case).
- On `gamma_pdf` (1,162 points, tolerance 2e-13) 81 points fail this way, 22 of them by more than
  1e-6 (lists `GAMMA_PDF_LOG_WHOLE` and `GAMMA_PDF_LOG_FRACTIONAL` in
  `crates/check-statrs/src/expected.rs`; `Erlang::pdf` fails the 76 with a whole-number shape). On
  `chi2_pdf` (1,032 points) 94 fail, 22 by more than 1e-6 (list `CHI2_PDF_LOG`; worst a factor of
  154 at df = 1e15).
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9503, a = 10^U(2.2, 10), x within 8 standard deviations: 1,387 of 1,500
  fail, worst 6.2e-5 at a = 9.2e9. Seed 9514, a = 10^U(10, 16), within 5: all 600 fail, worst a
  factor of 3.8e36 at a = 8.6e15.
- `ln_pdf` itself has the same absolute error; it has no dataset (no gap-map row asks for it).
- Nothing was sent to the crate's authors.
