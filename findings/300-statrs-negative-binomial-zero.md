# 300: statrs NegativeBinomial with r = 0 is accepted, but its cdf, sf and inverse_cdf panic and its pmf is NaN

- **Crate / version:** statrs 0.19.1 (`distribution::NegativeBinomial::cdf`, `sf`, `inverse_cdf`, `pmf` and `ln_pmf`)
- **Severity:** medium (a panic or NaN where an answer exists)
- **Status:** approved (Claude, checklist complete, 2026-12-26). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 128, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** r = 0, which `NegativeBinomial::new` accepts: every p and every count. 24 of 24 points of `reference/data/nbinom_zero.jsonl`; the list is `NBINOM_ZERO` in `crates/check-statrs/src/expected.rs`, the report [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, DiscreteCDF, NegativeBinomial};
use std::panic::catch_unwind;

fn main() {
    let d = NegativeBinomial::new(0.0, 0.3).unwrap();
    println!("{:?} {:?}", d.pmf(0), d.ln_pmf(0));
    println!("{:?}", catch_unwind(|| d.cdf(0)).is_err());
    println!("{:?}", catch_unwind(|| d.sf(5)).is_err());
    println!("{:?}", catch_unwind(|| d.inverse_cdf(0.5)).is_err());
}
```

Output (release and debug mode; `true` stands for a panic, "called `Result::unwrap()` on an `Err` value: ANotGreaterThanZero" or `BNotGreaterThanZero`):

```text
NaN NaN
true
true
true
```

## Expected

| r = 0, p = 0.3 | statrs | True value | SciPy 1.18.1 |
|---|---|---|---|
| pmf(0) | NaN | 1 | NaN |
| ln_pmf(0) | NaN | 0 | NaN |
| cdf(0) | panic | 1 | NaN |
| sf(5) | panic | 0 | NaN |
| inverse_cdf(0.5) | panic | 0 | NaN |

No failure comes before the zeroth success, so all the mass is at 0.

## Notes

- **Root cause:** `beta_reg(self.r, ...)` in `src/distribution/negative_binomial.rs`, which refuses a first argument of 0, and in `pmf` the logarithm of the gamma function at 0, infinite, less itself.
- **Second opinion** (checklist step 3): SciPy does not take r = 0 (NaN), so a second route: the probabilities for r = 1e-30 are within 1e-26 of these (`reference/tests/test_functions.py`).
- **Off the grid** (step 4): the answers do not depend on p, and on the count only through whether it is 0, so the 24 points cover every branch.
- The probabilities were already fixed by part 13 of the patch (finding 070); the cdf, sf and quantile were left out there.

## Fix

Part 128 (2026-12-26), part 17 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The cdf is 1 and the sf 0 for r = 0, whatever the count, and the quantile follows. The constructor accepts what it accepted before.

- **On the data:** every point passes, exactly.
- **Speed:** one comparison more.
