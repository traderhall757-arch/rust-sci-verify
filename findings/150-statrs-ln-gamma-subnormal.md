# 150: statrs ln_gamma is wrong in the fifth digit at subnormal x

- **Crate / version:** statrs 0.19.1 (`function::gamma::ln_gamma`, and through it `function::beta::ln_beta`)
- **Severity:** low (tiny inaccuracy: at most 6.2e-5 relative, and only for subnormal x below about 3.8e-315)
- **Status:** approved (Claude, checklist complete, 2026-12-15). Fixed in `crates/statrs-fix` by patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 121, 2026-12-25; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** subnormal x below about 3.8e-315: `ln_gamma(x)` is off by up to 6.2e-5 relative (at x = 5e-324 and 1.5e-323). Every normal x is within 3.7e-16 in the scan below. `ln_beta(a, b)` inherits the error whenever a or b is such an x: on the repository's `betaln` dataset (666 points, tolerance 2e-13) the 27 points with a = 5e-324 that would otherwise pass fail by 6.2e-5 (list `LN_BETA_SUBNORMAL` in `crates/check-statrs/src/expected.rs`).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::function::beta::ln_beta;
use statrs::function::gamma::ln_gamma;
fn main() {
    for x in [5e-324, 1e-320, 1e-310, 2.2250738585072014e-308, 1e-300] {
        println!("ln_gamma({x:e}) = {:?}", ln_gamma(x));
    }
    println!("ln_beta(5e-324, 1) = {:?}", ln_beta(5e-324, 1.0));
}
```

Output:

```text
ln_gamma(5e-324) = 744.4861895185626
ln_gamma(1e-320) = 736.8271753959633
ln_gamma(1e-310) = 713.8013788281542
ln_gamma(2.2250738585072014e-308) = 708.3964185322641
ln_gamma(1e-300) = 690.7755278982137
ln_beta(5e-324, 1) = 744.4861895185626
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| `ln_gamma(5e-324)` | 744.4861895185626 | 744.4400719213812 | `gammaln`: inf |
| `ln_gamma(1e-320)` | 736.8271753959633 | 736.8272408909739 | `gammaln`: inf |
| `ln_gamma(1e-310)` | 713.8013788281542 | 713.8013788281542 | `gammaln`: inf |
| `ln_beta(5e-324, 1)` | 744.4861895185626 | 744.4400719213812 | `betaln`: inf |

SciPy 1.18.1 is wrong too (inf), so the second opinion is a second route: ln Gamma(x) = -ln x - gamma x + O(x^2) (DLMF 5.7.1), so for x below 1e-300 it equals -ln x to about 1e-300 relative, which matches the mpmath values above to every digit; and ln B(a, 1) = -ln a exactly, tested as a closed form at a = 5e-324 in `test_betaln_matches_closed_forms` (`reference/tests/test_functions.py`).

## Fix

Part 121 (2026-12-25), patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): for subnormal x (and 0) `ln_gamma` is -ln x, the first term of DLMF 5.7.3; the others are below 1e-307. For every other x nothing changes.

- The `gammaln` dataset has no subnormal x, so 5e-324, 1e-320 and 1e-310 are in a test of the fix (`ln_gamma_logistic_logit_beyond_the_grid`). The 27 points of `betaln` pass, now through the new `ln_beta`.
- **Off the grid:** 1,000 subnormal and 500 normal x up to 0.1 (numpy `default_rng(12111)`): worst 3.7e-16; statrs is beyond 2e-13 at 564.
- `ln_gamma` at its poles and next to 1 and 2 is finding 030 and stays wrong (39 points).

## Notes

- Root cause (`src/function/gamma.rs:56-68`, the branch x < 0.5): the reflection formula uses `(f64_consts::PI * x).sin().ln()`. For a subnormal x the product `PI * x` is rounded to a multiple of 2^-1074, so its relative error is up to 2^-1075 / (pi x), for example `PI * 5e-324` is 1.5e-323 instead of 1.55e-323 (3.4% low). The logarithm turns that into an absolute error of the same size, about 6.2e-5 / 744 relative at x = 5e-324. Computing ln(PI) + ln(x) instead of ln(PI * x) for tiny x (where sin(PI x) = PI x to full precision) would avoid it.
- Finding 030 covers `ln_gamma` at the poles and next to 1 and 2; the `gammaln` dataset's smallest positive x is 1e-300, so it did not reach this.
- Severity is low: only subnormal arguments are affected (the grading of finding 147).
- Off-grid (scratch scan, not committed, rule 6): numpy `default_rng(150)`, 500 x log-uniform in [10^-323.3, 10^-307.6] and 300 in [10^-307.6, 0.1]; mpmath `loggamma` at 40 digits. 279 of the 500 subnormal points are beyond 2e-13 (the `gammaln` tolerance), the largest failing x is 3.79e-315 and the worst error 6.2e-5 at x = 1.5e-323; the worst of the 300 normal points is 3.7e-16.
- The other statrs functions that call `ln_gamma` at a subnormal argument inherit it; only `ln_beta` was checked here.
