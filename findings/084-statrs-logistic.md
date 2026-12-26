# 084: statrs logistic (expit) returns 0 where the true value is subnormal

- **Crate / version:** statrs 0.19.1 (`statrs::function::logistic::logistic`)
- **Severity:** low (only results below the smallest normal double, 2.2e-308, are affected;
  wrong under this repository's error metric, see `docs/conventions.md`)
- **Status:** approved (Claude, checklist complete, 2026-12-15); checklist steps 1, 3, 4 and 5 were done in part 63 (2026-12-11); part 92 added the `expit` dataset, whose mpmath route is tested in `reference/tests/test_functions.py` (step 2), and the `logistic` check to `check-statrs`, so the expected failures now cite it. Fixed in `crates/statrs-fix` by patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 121, 2026-12-25; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** x < -709.78, where 1/(1+e^-x) is subnormal down to x = -745.13; error
  above the tolerance 1e-13 for x in about (-738.3, -709.78), above 1e-6 in about (-722.2, -709.78).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
fn main() {
    for x in [-709.0, -709.8, -720.0] {
        println!("logistic({x}) = {:e}", statrs::function::logistic::logistic(x));
    }
}
```

Output: 1.2168e-308, 0e0, 0e0.

## Expected

| x | Crate | mpmath (true value) | SciPy expit |
|---|---|---|---|
| -709.8 | 0 | 5.467e-309 | 0 (same flush) |
| -720 | 0 | 2.03e-313 | 0 |

mpmath 1/(1+exp(-x)) at 50 and 100 digits; e^x / (1 + e^x) is a second route. SciPy flushes
the same way, so the second opinion is the second route.

## Fix

Part 121 (2026-12-25), patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): below -705, where 1 + e^x is 1 in doubles, `logistic` is e^x; from there up nothing changes.

- **Dataset** ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): all 11 failing points of `expit` pass. Worst error 2.2e-16.
- **Off the grid:** 4,300 random x, 1,500 of them in [-760, -690] (numpy `default_rng(12109)`): worst 1.7e-16; statrs is beyond 1e-13 at 587.
- **Speed:** the same.

## Notes

- Root cause: `src/function/logistic.rs:9`, `1.0 / ((-p).exp() + 1.0)`: `exp(-p)`
  overflows for p < -709.78. For negative p, `p.exp() / (1.0 + p.exp())` keeps the subnormal.
- Off-grid (scratch scan, `default_rng(63)`): x U(-760, -700), 400 points: 81 errors above
  1e-6, x in -722.2..-710.1. Elsewhere errors <= 1.9e-14.
- On the `expit` dataset (part 92: 625 points, x = -50..50 step 0.25, decades, subnormal and
  infinite x, and a tail crossing -709.78 and -745.13; tolerance 1e-13), 11 points fail, x = -709.79
  to -735 (list `LOGISTIC` in `crates/check-statrs/src/expected.rs`): 0 where the true value is
  5.5e-309 to 6.2e-320 (errors 0.25 to 2.8e-12 relative to the smallest normal double). SciPy
  1.18.1 is wrong at the same 11 (both wrong). xsf 0.7.0's `expit`, which switches to e^x where
  e^-x overflows, passes all 625 points. The other 614 points pass, including -740 and below,
  where the true value is below 1e-13 of the smallest normal double. The dataset's mpmath route is
  tested against (1 + tanh(x / 2)) / 2 and the tail series e^x - e^(2x)
  (`test_expit_matches_the_tanh_route`, `test_expit_tail_matches_the_series_and_the_ends_are_its_limits`).
- Gap-map row `scipy.special.expit`.
