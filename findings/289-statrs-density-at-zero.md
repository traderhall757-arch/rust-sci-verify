# 289: statrs Chi and FisherSnedecor densities are 0 at x = 0 where the formula gives another value

- **Crate / version:** statrs 0.19.1 (`distribution::Chi::pdf` and `FisherSnedecor::pdf`, and their `ln_pdf`)
- **Severity:** high (silently wrong: 0 where the density is 0.798, 1 or infinite)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** x = 0 exactly, for `Chi` with one degree of freedom (sqrt(2/pi)) and `FisherSnedecor` with up to two in the numerator (infinite for d1 < 2, 1 for d1 = 2): 1 of 470 points of `reference/data/chi_pdf.jsonl` and 27 of 2,155 of `f_pdf.jsonl`, 18 of them tagged pole. The lists are `CHI_PDF_AT_ZERO` and `F_PDF_AT_ZERO` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). `ln_pdf` gives -inf there.

A density may take any value at a single point without changing a probability, so this was a question for the owner (question 28). The answer of 2026-12-26 is "Count them as wrong": the formula's value counts at an end of the support (`docs/conventions.md`).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Chi, Continuous, FisherSnedecor, Gamma};
fn main() {
    println!("{:?}", Chi::new(1).unwrap().pdf(0.0));
    println!("{:?}", Chi::new(1).unwrap().pdf(1e-300));
    println!("{:?}", FisherSnedecor::new(2.0, 5.0).unwrap().pdf(0.0));
    println!("{:?}", FisherSnedecor::new(1.0, 5.0).unwrap().pdf(0.0));
    println!("{:?}", FisherSnedecor::new(1.0, 5.0).unwrap().pdf(1e-300));
    println!("{:?}", Gamma::new(0.5, 1.0).unwrap().pdf(0.0)); // follows its formula
}
```

Output:

```text
0.0
0.7978845608028655
0.0
0.0
3.796066898224945e149
inf
```

## Expected

| Input | statrs | True value | SciPy 1.18.1 |
|---|---|---|---|
| `Chi`, k = 1, x = 0 | 0 | sqrt(2/pi) = 0.7978845608028654 | 0.7978845608028654 |
| `FisherSnedecor`, d1 = 2, d2 = 5, x = 0 | 0 | 1 | 1 |
| `FisherSnedecor`, d1 = 1, d2 = 5, x = 0 | 0 | infinite | inf |

The chi density is proportional to x^(k - 1), which is 1 for k = 1; the F density is x^(d1/2 - 1) times a factor that is 1 for d1 = 2. statrs's own values just above 0 (second and fifth lines) and its `Gamma`, `ChiSquared`, `Beta`, `Weibull`, `Exp` and `Erlang` densities at 0 follow their formulas.

## Notes

- Root cause: `if x.is_infinite() || x <= 0.0 { 0.0 }` in `src/distribution/chi.rs` and `fisher_snedecor.rs`. statrs's test of `Chi` expects the 0.
- Checklist step 2: the values are the limits from the right of the datasets' mpmath routes, tested in `reference/tests/test_functions.py`.
- Looked for in statrs's other densities at the ends of their supports (`Gamma`, `ChiSquared`, `Erlang`, `Beta`, `Weibull`, `Exp`, `InverseGamma`, `Pareto`, `Uniform`, `Triangular`, `Levy`, `LogNormal`): none answers 0 where its formula has another value. `Triangular` with the mode at the minimum is NaN there, and `Levy` is NaN at x = 1e-300; no dataset holds these densities yet (part 128).

## Fix

Part 127 (2026-12-26), part 14 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch): at 0, of either sign, both densities give the limit from the right, and `ln_pdf` its logarithm. No signature changes.

- **On the data:** all 28 points pass. The 18 where the density is infinite give infinity, which is accepted at a pole.
- **Speed:** the same.
- One of statrs's tests changes: `Chi` with one degree of freedom at 0 expects sqrt(2/pi), and its logarithm.
