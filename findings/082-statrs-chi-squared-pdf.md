# 082: statrs ChiSquared::pdf (Gamma::pdf) is NaN, inf or 0 where the density is a finite number or 0

- **Crate / version:** statrs 0.19.1 (`Gamma::pdf` for shapes up to 160, and `ChiSquared::pdf` and `Erlang::pdf`, which call it; `ln_pdf` has no such overflow)
- **Severity:** high (silently wrong: inf at the mode of an ordinary gamma density, 0 instead of 1.54e-281; NaN where the answer is 0)
- **Status:** approved (Claude, checklist complete, 2026-12-23); draft from the part 63 spot check (2026-12-11) until part 95 added the `gamma_pdf` and `chi2_pdf` datasets. Fixed in `crates/statrs-fix` by patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 122, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** shapes a up to 160 (chi-squared: df = 2a up to 320), other than a = 1:
  - **inf** near the mode for a from about 133 (df from about 266), and at x of a few hundred from a of about 123, where `x^(a - 1)` overflows;
  - **NaN** in the upper tail for a > 1 (true value 0 or a small normal number), once `x^(a - 1)` overflows while `exp(-x)` underflows: x of about 1e3 at a = 150, 4e4 at a = 76, 1e300 at a = 2.5;
  - **0** in the upper tail for a from about 3, x from about 746 (chi-squared: 1490), where `exp(-x)` underflows but the product is a representable double;
  - **inf** at subnormal x (below about 2e-309) for a below about 0.04, where `x^(a - 1)` overflows but the density, about a x^(a - 1), does not.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{ChiSquared, Continuous, Gamma};
fn main() {
    for (k, x) in [(50.0, 1500.0), (7.0, 1500.0), (7.0, 1e300), (50.0, 1e300)] {
        let d = ChiSquared::new(k).unwrap();
        println!("ChiSquared({k}).pdf({x:e}) = {:e}", d.pdf(x));
    }
    for (a, x) in [
        (150.0, 150.0),
        (143.0, 155.0),
        (160.0, 100.0),
        (100.0, 1000.0),
        (150.0, 1000.0),
        (2.5, 1e300),
        (0.005, 1e-310),
    ] {
        let d = Gamma::new(a, 1.0).unwrap();
        println!("Gamma({a}, 1).pdf({x:e}) = {:e}", d.pdf(x));
    }
}
```

Output:

```text
ChiSquared(50).pdf(1.5e3) = 0e0
ChiSquared(7).pdf(1.5e3) = 0e0
ChiSquared(7).pdf(1e300) = NaN
ChiSquared(50).pdf(1e300) = NaN
Gamma(150, 1).pdf(1.5e2) = inf
Gamma(143, 1).pdf(1.55e2) = inf
Gamma(160, 1).pdf(1e2) = inf
Gamma(100, 1).pdf(1e3) = 0e0
Gamma(150, 1).pdf(1e3) = NaN
Gamma(2.5, 1).pdf(1e300) = NaN
Gamma(0.005, 1).pdf(1e-310) = inf
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| chi2 (df, x) = (50, 1500) | 0 | 1.5377057138633344e-281 | 1.537705713863405e-281 |
| chi2 (7, 1500) | 0 | 4.4076e-320 (subnormal) | 4.4076e-320 |
| chi2 (7, 1e300), (50, 1e300) | NaN | 0 | 0 |
| gamma (a, x) = (150, 150) | inf | 0.03255540945683655 | 0.03255540945683455 |
| gamma (143, 155) | inf | 0.0190914537379117 | 0.019091453737912493 |
| gamma (160, 100) | inf | 1.2624539678625098e-08 | 1.2624539678625525e-08 |
| gamma (100, 1000) | 0 | 5.438942180826246e-294 | 5.43894218082628e-294 |
| gamma (150, 1000) | NaN | 1.332649512857283e-248 | 1.332649512857202e-248 |
| gamma (2.5, 1e300) | NaN | 0 | 0 |
| gamma (0.005, 1e-310) | inf | 1.413235388879524e+306 | 1.4132353888794268e+306 |

SciPy 1.18.1 is within the tolerance (2e-13) at every row.

## Fix

Part 122 (2026-12-26), patch 0003 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): for a shape a > 1 the density is `rate` times the Poisson probability of k = a - 1 at the mean t = rate x, computed in
Loader's saddle-point form (from the paper, "Fast and Accurate Computation of Binomial Probabilities", 2000; not R's code, which is GPL):
`rate R(k) / k exp(-D(k, t))`, R(k) = k^k e^-k / Gamma(k), with the deviance D(k, t) = k ln(k / t) + t - k carried in two doubles. For a <= 1 it is the plain formula
with one exponential. The factor and the exponent are only multiplied at the end, so neither overflows or underflows alone. An infinite x gives 0, as
before, and an infinite shape or rate NaN.

- **Datasets** ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): all 116 points of `gamma_pdf`, 98 of `chi2_pdf` and 110 of `Erlang` pass, and so do those of finding 162. Worst errors
  6.6e-14 (`Gamma`, `Erlang`) and 1.5e-13 (`ChiSquared`, at df = 0.1, x = 5e-324).
- **Off the grid:** 105,000 random points (Python `random.Random(seed + i)`, seeds 12201 to 12204, one stream for each of 14 regions: ordinary shapes, the mode from shape 100 to 160, shapes to 1.8e308, tiny and subnormal x, shapes
  within 1e-15 of 1, rates from 1e-300 to 1e300, chi-squared and Erlang). None beyond 2e-13, worst 1.6e-13 (subnormal x); `ln_pdf` within 3.6e-14, or 2.0e-14 absolute where the density is close to 1. The released crate is beyond 2e-13 at
  46,286 of them.
- **Speed:** 74 ns a call instead of 42 for shapes 0.1 to 100, 58 instead of 26 for 200 to 1e6 (`ln_pdf` 66 instead of 24 and 52 instead of 20), `ChiSquared` 96 instead of 59; shape 1 takes 13 instead of 5.

## Notes

- Root cause: `src/distribution/gamma.rs:369` computes
  `rate.powf(shape) * x.powf(shape - 1.0) * (-rate * x).exp() / gamma(shape)` for shapes up to
  160 (`chi_squared.rs:293` delegates to it). The first power overflows on its own (inf, or
  inf * 0 = NaN), and an underflowing `exp` loses a product that is representable. Combining
  the terms in logs, as `ln_pdf` does, avoids both but loses digits for large shapes (finding
  162); Loader's saddle-point form avoids all of it.
- **Corrections to the draft:** it gave the inf range as shapes 144 to 160; it starts at about
  133 near the mode (123 further out). NaN also hides normal values, not only 0. The inf at
  subnormal x is new. The draft's 1.4e-5 loss at shape 1e10 is finding 162.
- Checklist step 2 (part 95): the datasets' route (`_mp_gamma_density`, `_mp_chi2_density` in
  `reference/rsv_reference/functions.py`) is tested in `reference/tests/test_functions.py`
  against the direct product with mpmath's own gamma function at every grid point, closed forms
  (a = 1/2 and 1, df = 1 and 2) and the recurrence f(x; a + 1) = f(x; a) x / a.
- On `gamma_pdf` (1,162 points, tolerance 2e-13) `Gamma::pdf` fails 116 points this way (68 NaN,
  40 inf, 8 zero; lists `GAMMA_PDF_WHOLE` and `GAMMA_PDF_FRACTIONAL` in
  `crates/check-statrs/src/expected.rs`), and `Erlang::pdf` the 110 of them with a whole-number
  shape. On `chi2_pdf` (1,032 points) `ChiSquared::pdf` fails 98 (49 NaN, 44 inf, 5 zero; list
  `CHI2_PDF`). At every other point with a <= 160 it is right.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9500, 1,500 points, a = 10^U(-2, 2.2), x = 10^U(-2, 5): 27 NaN, 4 zero,
  3 inf. Seed 9501, a U(100, 160), x within 8 standard deviations of a: 384 of 1,500 inf, a from
  133. Seed 9502, a = 10^U(-3, 0), x = 10^U(-323, -290): 62 inf, a up to 0.037, x up to 1.9e-309.
  Seed 9504, chi-squared, df = 10^U(-1, 3): 32 NaN, 9 inf, 3 zero. The first two scans also
  hold 4 points off by 2.05e-13 to 2.15e-13, just past the tolerance: rounding in the product.
  Where `exp(-x)` is subnormal (x from 708; chi-squared 1416) but not yet 0, the product keeps
  only its few digits: chi-squared(6.98) at x = 1476 is 6.578653643e-315 instead of
  6.575927927e-315.
- Gap-map rows `scipy.stats.chi2.pdf` and `scipy.stats.gamma.pdf`. The Milestone 7 patch does
  not cover the densities; part 122's does.
- Nothing was sent to the crate's authors.
