# 157: scirs2-special inv_boxcox loses up to 10 digits for small lambda

- **Crate / version:** scirs2-special 0.6.6 (`inv_boxcox`; without default features)
- **Severity:** low (relative errors of up to 1e-6, largest for lambda near 1e-10)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** |lambda| below about 1e-3 and above about 1e-16. The error grows as lambda shrinks, up to about 1e-6 just above |lambda| = 1e-10; below 1e-10 the crate returns e^y, off by lambda y^2 / 2 (up to 5e-7 for |y| = 100).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
use scirs2_special::inv_boxcox;
fn main() {
    for (y, l) in [(0.0087, 1.03e-10), (0.5, 1e-8), (-100.0, -1e-8), (1.1, 1e-4), (100.0, 9e-11), (2.0, 0.5)] {
        println!("inv_boxcox({y}, {l:e}) = {:e}", inv_boxcox(y, l).unwrap());
    }
}
```

Output:

```text
inv_boxcox(0.0087, 1.03e-10) = 1.0087386603765922e0
inv_boxcox(0.5, 1e-8) = 1.6487212636291988e0
inv_boxcox(-100, -1e-8) = 3.720262014951115e-44
inv_boxcox(1.1, 1e-4) = 3.0039842907280874e0
inv_boxcox(100, 9e-11) = 2.6881171418161356e43
inv_boxcox(2, 5e-1) = 4e0
```

## Expected

| Input (y, lambda) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 0.0087, 1.03e-10 | 1.0087386603765922 | 1.0087379549896194 | 1.0087379549896194 |
| 0.5, 1e-8 | 1.6487212636291988 | 1.6487212686392265 | 1.6487212686392265 |
| -100, -1e-8 | 3.720262014951115e-44 | 3.7202619843458007e-44 | 3.720261984345787e-44 |
| 1.1, 1e-4 | 3.0039842907280874 | 3.0039842907264505 | 3.0039842907264505 |
| 100, 9e-11 | 2.6881171418161356e43 | 2.688115932163701e43 | 2.6881159321636893e43 |
| 2, 0.5 (right) | 4 | 4 | 4 |

SciPy 1.18.1 agrees with mpmath within 1e-13 at every row, and so does (1 + lambda y)^(1 / lambda) at 80 digits.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). It is exp(ln_1p(lambda y) / lambda), and exp(y (1 - lambda y / 2)) for |lambda y| below 1e-9, which holds for lambda = 0 too. All 1,261 points pass (118 failed), worst error 7.0e-15 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 1,478 pairs with |lambda| from 1e-16 to 10 and |y| from 1e-4 to 100. The release is wrong at 761, the fix at none (worst 1.8e-14).

What changes for users: 28 instead of 25 nanoseconds. `inv_boxcox1p` has the same loss in code of its own and is unchanged (a lead in `docs/status.md`).

## Notes

- Root cause: `src/boxcox.rs`, `inv_boxcox`: `(lmbda * y + one).powf(one / lmbda)` rounds 1 + lambda y to a double, and the power 1 / lambda multiplies that rounding (up to 1.1e-16) by 1 / |lambda|. exp(ln_1p(lambda y) / lambda) has no such loss. Below |lambda| = 1e-10 it switches to `y.exp()`, which leaves out the factor exp(-lambda y^2 / 2).
- xsf `inv_boxcox` is wrong only for lambda below about 1e-311 (finding 134), where scirs2-special is right.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9405)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): |lambda| = 10^U(-16, 1), |y| = 10^U(-4, 2), both signs, keeping the 3,916 of 4,000 points with 1 + lambda y > 0. 1,990 fail, |lambda| from 1.1e-16 to 9.8e-4; worst 1.0e-6 at (0.0087, 1.03e-10).
- On the `inv_boxcox` dataset (1,261 points, tolerance 1e-13) 118 points fail, worst 1.0e-8, lambda = +-1e-8 and +-1e-4 (list `INV_BOXCOX` in `crates/check-scirs2-special/src/expected.rs`); the 52 points where SciPy and xsf are wrong pass.
- Nothing was sent to the crate's authors.
