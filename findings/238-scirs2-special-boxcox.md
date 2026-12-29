# 238: scirs2-special boxcox loses digits for small lambda and for values near 1

- **Crate / version:** scirs2-special 0.6.6 (`boxcox`, used by `boxcox_array`; without default features)
- **Severity:** low (relative errors of up to about 1e-6 for ordinary values, largest for |lambda| near 1e-10); for y within about 1e-10 of 1 all digits are lost, but the result itself is then that small
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) |lambda ln y| below about 1e-3: the relative error is about 1e-16 / |lambda ln y|, so also for ordinary lambda where y is close to 1 (1.00000001 at lambda 0.5: 6.1e-9 off; one unit above 1: 0). (2) 0 < |lambda| < 1e-10: ln y, as finding 143, up to
  3.6e-8 off at the largest doubles.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
use scirs2_special::boxcox;
fn main() {
    for (y, lambda) in [(2.0, 0.5), (2.0, 1e-3), (2.0, 1e-6), (2.0, 1.1e-10), (2.0, 5e-11), (1.00000001, 0.5), (1.0000000000000002, 0.5)] {
        println!("{y} {lambda:e}: {:?}", boxcox(y, lambda).unwrap());
    }
}
```

Output:

```text
2 5e-1: 0.8284271247461903
2 1e-3: 0.6933874625807412
2 1e-6: 0.6931474207938493
2 1.1e-10: 0.6931465502578827
2 5e-11: 0.6931471805599453
1.00000001 5e-1: 9.99999993922529e-9
1.0000000000000002 5e-1: 0.0
```

## Expected

| y, lambda | Crate | mpmath (true value) | SciPy `boxcox` |
|---|---|---|---|
| 2, 0.5 | 0.8284271247461903 | 0.82842712474619010 | 0.8284271247461901 |
| 2, 1e-3 | 0.6933874625807412 | 0.69338746258063254 | 0.6933874625806326 |
| 2, 1e-6 | 0.6931474207938493 | 0.69314742078650777 | 0.6931474207865077 |
| 2, 1.1e-10 | 0.6931465502578827 | 0.69314718058637023 | 0.6931471805863701 |
| 2, 5e-11 | 0.6931471805599453 | 0.69314718057195663 | 0.6931471805719566 |
| 1.00000001, 0.5 | 9.99999993922529e-9 | 9.9999999142252907e-9 | 9.99999991422529e-9 |
| 1 + 2^-52, 0.5 | 0 | 2.2204460492503130e-16 | 2.2204460492503128e-16 |

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). It is expm1(lambda ln x) / lambda where |lambda ln x| is below 1, ln x (1 + lambda ln x / 2) where it is below 1e-9, which holds for lambda = 0 too, and as before else. All 116 points pass (49 failed), worst error 3.9e-16 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 1,500 pairs with x from 0.01 to 1e4 or next to 1 and |lambda| from 1e-16 to 10. The release is wrong at 822, the fix at none.

What changes for users: 30 instead of 28 nanoseconds. `boxcox_array` calls `boxcox`. `boxcox1p` has the same loss in code of its own and is unchanged (a lead in `docs/status.md`).

## Notes

- Root cause: `src/boxcox.rs:83`, `(x.powf(lmbda) - one) / lmbda`: the power is rounded near 1 and the subtraction keeps only the digits beyond. `(lmbda * x.ln()).exp_m1() / lmbda` loses nothing (SciPy, xsf and u-numflow use it). Below
  1e-10 line 78 switches to the logarithm. Finding 157 is the same switch in `inv_boxcox`.
- Checklist step 2: the route and its tests are those of finding 143. On `boxcox` the crate fails 49 of 116 points, list `BOXCOX` in `crates/check-scirs2-special/src/expected.rs`.
- Off-grid (scratch scan, not committed, rule 6; numpy `default_rng(10905)`, 1,500 points each): y from 0.01 to 1e4 with |lambda| from 0.01 to 3: 2 wrong, worst 4.7e-13; |lambda| from 1e-10 to 0.01: 1,160 wrong, worst 3.0e-6; |lambda| from 1e-13 to
  1e-10: 1,439 wrong, worst 4.4e-10; y within 1e-6 of 1 with |lambda| from 0.1 to 3: 1,499 wrong, worst 1.6e-7.
- Gap-map row `scipy.stats.boxcox`, where the crate is a partial match (a given lambda only).
- Nothing was sent to the crate's authors.
