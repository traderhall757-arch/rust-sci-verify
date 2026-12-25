# 134: xsf inv_boxcox is wrong for subnormal lambda (SciPy has the same bug)

- **Crate / version:** xsf 0.7.0 (`inv_boxcox`)
- **Severity:** low (only subnormal lambda, |lambda| below about 8.3e-312; SciPy gives the same values)
- **Status:** fixed upstream (xsf 0.8.0, checked in part 147, 2026-12-25); before that approved (Claude, checklist complete, 2026-12-15); checklist steps 1, 3, 4 and 5 were done in part 63d (2026-12-11); part 92 added the `inv_boxcox` dataset, whose mpmath route is tested in `reference/tests/test_functions.py` (step 2), and the `inv_boxcox` check to `check-xsf`, so the expected failures now cite it
- **Affected inputs:** subnormal lambda: lambda * y keeps only a few bits, so the result is exp(round(lambda y) / lambda) instead of about e^y (43 of 139 subnormal cases above 1e-6). Normal lambda, down to 1e-305, gives the same values as SciPy (worst 1.1e-13 on the fixed cases, 7.1e-15 on the scan).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
// inverse Box-Cox (1 + lmbda*y)^(1/lmbda) at subnormal lmbda; true value ~ exp(y)
fn main() {
    for (y, l) in [(0.3, 5e-324), (1.1, 5e-324), (5.55, 5e-324), (1.1, 1e-320), (0.3, 1e-300)] {
        println!("inv_boxcox({y}, {l:e}) = {:?}", xsf::inv_boxcox(y, l));
    }
}
```

Output:

```text
inv_boxcox(0.3, 5e-324) = 1.0
inv_boxcox(1.1, 5e-324) = 2.718281828459045
inv_boxcox(5.55, 5e-324) = 403.4287934927351
inv_boxcox(1.1, 1e-320) = 3.0035723739090514
inv_boxcox(0.3, 1e-300) = 1.3498588075760032
```

## Expected

| (y, lambda) | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| (0.3, 5e-324) | 1.0 | 1.3498588075760032 | 1.0 |
| (1.1, 5e-324) | 2.718281828459045 | 3.0041660239464334 | 2.718281828459045 |
| (5.55, 5e-324) | 403.4287934927351 | 257.23755590577474 | 403.4287934927351 |
| (1.1, 1e-320) | 3.0035723739090514 | 3.0041660239464334 | 3.0035723739090514 |
| (0.3, 1e-300) | 1.3498588075760032 | 1.3498588075760032 | 1.3498588075760032 |

mpmath: exp(log1p(lambda y) / lambda) at 50 and 100 digits; (1 + lambda y)^(1/lambda) at 2,600
bits gives the same doubles.

## Notes

- Root cause: `src/scipy_special/boxcox.rs:103` forms `lambda * y`, which for subnormal lambda
  keeps a few bits (0.3 * 2^-1074 rounds to 0); line 109 divides `ln_1p` of it by lambda, so
  the rounding is magnified (here exp(0) = 1). This is a translation of SciPy's
  exp(log1p(lmbda * x) / lmbda), which has the same problem. A series exp(y (1 - lambda y / 2 +
  ...)) for tiny |lambda y| avoids it.
- Off-grid (part 63d scratch scan, numpy `default_rng(63)`, 300 cases, y = U(-50, 50), lambda =
  +-10^U(-323.3, -290)): subnormal lambda 100 of 139 above 4.5e-13 and 43 above 1e-6 (worst 0.56
  at (5.55, 5e-324)); normal lambda (161 cases) worst 7.1e-15. SciPy's errors are identical.
- SciPy shares this bug; per rule 8 in CLAUDE.md, nothing goes to SciPy or xsf without the
  owner's approval.
- On the `inv_boxcox` dataset (part 92: 1,261 points, y in {0, +-5e-324, ..., +-100} times lambda
  in {0, +-5e-324, +-1e-320, +-1e-310, +-2^-1022, ..., +-10} with 1 + lambda y > 0; tolerance
  1e-13), 52 points fail, all at lambda = +-5e-324 or +-1e-320 and a y that the product lambda y
  cannot keep (list `INV_BOXCOX` in `crates/check-xsf/src/expected.rs`; worst 0.65 at
  (-0.5, +-5e-324), where xsf returns exactly 1 for e^-0.5). Whole-number y such as 2, 10
  and 100 pass there, since lambda y is then exact. SciPy 1.18.1 is wrong at the same 52 (both
  wrong). Every point with lambda = 0, +-1e-310 or a normal lambda passes. The dataset's mpmath
  route is tested against (1 + lambda y)^(1/lambda) at 3,000 bits and the series
  exp(y (1 - t/2 + t^2/3 - ...)), t = lambda y (`test_inv_boxcox_matches_the_power_at_3000_bits`,
  `test_inv_boxcox_matches_the_series_for_tiny_lambda_y`).
- Gap-map row `scipy.special.inv_boxcox` (`docs/gap-map/spot-checks.csv`).

## Fixed in 0.8.0

Checked in part 147 (2026-12-25) with the program above and `xsf@=0.8.0`: 1.3498588075760032, 3.0041660239464334, 257.23755590577474 and 3.0041660239464334 for the first four lines, the true values. Where |lambda y| is below 1.5e-154, 0.8.0 returns exp(y), the limit, so the product is no longer needed.

- On `inv_boxcox` all 1,261 points pass (worst 1.4e-14), so the list `INV_BOXCOX` is gone. SciPy 1.18.1 still fails at the 52.
- Off-grid (scratch scan, not committed, rule 6; numpy `default_rng(14713)`): 3,000 points with y in U(-50, 50) and |lambda| = 10^U(-323.3, -290), and 1,442 with y in U(-20, 20), |lambda| = 10^U(-20, 1) and 1 + lambda y > 0. 0.7.0 fails 1,090 of the 4,442, 0.8.0 none (worst 5.2e-15).
