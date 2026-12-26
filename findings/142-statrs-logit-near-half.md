# 142: statrs logit loses relative accuracy near p = 1/2

- **Crate / version:** statrs 0.19.1 (`function::logistic::logit`)
- **Severity:** low (the relative error reaches 0.5, but the absolute error is never above 2.9e-16; SciPy 1.18.1 is exact on the same inputs)
- **Status:** approved (Claude, checklist complete, 2026-12-15); checklist steps 1, 3, 4 and 5 were done in parts 63d and 72 (2026-12-11 and 2026-12-12; the owner overruled the part 63 pass in part 72, "Overrule all three"); part 92 added the `logit` dataset, whose mpmath route is tested in `reference/tests/test_functions.py` (step 2), and the `logit` check to `check-statrs`, so the expected failures now cite it. Fixed in `crates/statrs-fix` by patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)) (part 121, 2026-12-25; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** p near 1/2. The relative error is above 1e-13 when |p - 1/2| is below about 2.6e-4 and above 1e-6 when it is below about 2.6e-11; at most 3.2e-14 when |p - 1/2| is above 1e-3.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::function::logistic::logit;
fn main() {
    for p in [0.49999999999999994_f64, 0.5000000000000001, 0.5 + 1e-12, 0.5 + 1e-8, 0.5003, 0.75] {
        println!("logit({p:e}) = {:e}", logit(p));
    }
}
```

Output:

```text
logit(4.9999999999999994e-1) = -1.1102230246251565e-16
logit(5.000000000000001e-1) = 4.440892098500625e-16
logit(5.00000000001e-1) = 3.9999115131115144e-12
logit(5.0000001e-1) = 4.000000028916877e-8
logit(5.003e-1) = 1.200000143999948e-3
logit(7.5e-1) = 1.0986122886681098e0
```

## Expected

| Input p | Crate | mpmath (true value) | SciPy `logit` |
|---|---|---|---|
| 0.49999999999999994 (1/2 - 2^-54) | -1.1102230246251565e-16 | -2.220446049250313e-16 | -2.220446049250313e-16 |
| 0.5000000000000001 (1/2 + 2^-53) | 4.440892098500625e-16 | 4.440892098500626e-16 | 4.440892098500626e-16 |
| 0.500000000001 | 3.9999115131115144e-12 | 3.999911513119514e-12 | 3.999911513119514e-12 |
| 0.50000001 | 4.000000028916877e-8 | 4.000000020099038e-8 | 4.000000020099037e-8 |
| 0.5003 | 1.200000143999948e-3 | 1.200000143999899e-3 | 1.200000143999899e-3 |
| 0.75 | 1.0986122886681098 | 1.0986122886681098 | 1.0986122886681098 |

Relative errors: 0.5, 2.2e-16, 2.0e-12, 2.2e-9, 4.1e-14 and 0. The mpmath value is
log(p / (1 - p)) at 50 and 100 digits; the second route log1p(2p - 1) - log1p(1 - 2p)
agrees to at least 39 digits at every row, and SciPy agrees within one ulp.

## Fix

Part 121 (2026-12-25), patch 0002 (in git history at `508c000`; since part 123 part of [the combined patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch)): for p in [1/4, 3/4] `logit` is ln(1 + (2p - 1) / (1 - p)) through `ln_1p`; 2p - 1 is exact there (Sterbenz's lemma). Elsewhere nothing changes.

- **Dataset** ([reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): all 40 failing points of `logit` pass. Worst error 2.6e-16.
- **Off the grid:** 5,800 random p, 3,000 of them near 1/2 (numpy `default_rng(12110)`): worst 3.0e-16; statrs is beyond 1e-13 at 1,851. At 24 of the 351 grid points the last digit is one worse than before.
- **Speed:** 6.7 ns a call instead of 5.6.

## Notes

- Root cause: `src/function/logistic.rs:24` computes `(p / (1.0 - p)).ln()`. Near 1/2 the
  ratio is close to 1 and is rounded before the log, so the rounding of the ratio (up to
  2.2e-16 absolute) is a large share of the small result. 2p - 1 is exact for p in
  [1/4, 1], so for example `(2p - 1).ln_1p() - (1 - 2p).ln_1p()` there, or the log of the
  ratio elsewhere, is accurate.
- Part 63 passed this row under max(1e-13, 2 kappa 2^-53) with kappa = |p logit'(p) /
  logit(p)|, about 1 / (2 |p - 1/2|) near 1/2 (9e15 at the first row), so the allowance
  was about 2. The owner overruled that call in part 72 because the error is avoidable:
  SciPy is exact on every point (`docs/judgment-calls-review.md`).
- Severity low, as for finding 127: the relative error is large but the absolute error is
  at the rounding level of numbers near 1.
- Off-grid (part 72 scratch scan): numpy `default_rng(72)`, p = 1/2 + d with |d|
  log-uniform from about 5e-17 to 0.4999, both signs, plus 1/2 +- 2^-54, 1/2 +- 2^-53 and
  1/2 + 2^-52; 3,581 points run through statrs itself. 2,442 are beyond 1e-13 (the widest
  at |p - 1/2| = 2.6e-4), 265 beyond 1e-6 (widest 2.6e-11), worst 0.5; SciPy's worst is
  2.1e-16. statrs also panics on NaN (`checked_logit` returns `None`, which `logit`
  unwraps), as recorded in part 63.
- On the `logit` dataset (part 92: 351 points, p in steps of 1/128 and 1/100, the doubles next to
  1/2 and 1/2 +- 10^-k and 2.6 x 10^-k, small p down to 5e-324 and p up to 1 - 2^-53; p = 0 and 1
  are poles; tolerance 1e-13), 40 points fail, every one with |p - 1/2| from 2^-54 to 2.6e-4 (list
  `LOGIT` in `crates/check-statrs/src/expected.rs`; worst 0.5 at 1/2 - 2^-54). SciPy 1.18.1 and
  xsf 0.7.0's `logit` pass every point (worst 2.5e-16 for xsf). statrs returns -inf and +inf at the
  poles (conventions). The other 309 points pass. The dataset's mpmath route (2 atanh(2p - 1) for
  1/4 <= p <= 3/4, log p - log1p(-p) elsewhere) is tested against log(p / (1 - p)) at 400 digits
  (`test_logit_matches_the_ratio_at_400_digits`).
- Gap-map row `scipy.special.logit` (`docs/gap-map/spot-checks.csv`).
