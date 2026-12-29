# 155: scirs2-special expit returns 0 where the true value is subnormal

- **Crate / version:** scirs2-special 0.6.6 (`expit`; without default features)
- **Severity:** low (only results below the smallest normal double, 2.2e-308, are affected; the same as statrs `logistic`, finding 084)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** x below -709.78, where 1 / (1 + e^-x) is subnormal down to x = -745.13; beyond the tolerance 1e-13 for x from about -738.3 to -709.78, beyond 1e-6 from about -721.9.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
fn main() {
    for x in [-709.0, -709.8, -720.0] {
        println!("expit({x}) = {:e}", scirs2_special::expit(x));
    }
}
```

Output:

```text
expit(-709) = 1.216780750623423e-308
expit(-709.8) = 0e0
expit(-720) = 0e0
```

## Expected

| x | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| -709 | 1.216780750623423e-308 | 1.216780750623423e-308 | 1.216780750623423e-308 |
| -709.8 | 0 | 5.467348342354227e-309 | 0 |
| -720 | 0 | 2.0322308024e-313 | 0 |

SciPy 1.18.1 flushes the same way, so the second opinion is the second route of finding 084 (e^x / (1 + e^x), and the tail series e^x - e^(2x)), tested in `reference/tests/test_functions.py`.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). For x < 0 it is e^x / (1 + e^x), which keeps the subnormal results. All 625 points pass (11 failed), worst error 2.3e-16 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 1,000 values of x from -760 to 60. The release is wrong at 31, the fix at none.

What changes for users: 22 instead of 20 nanoseconds. `expit_array` calls `expit`.

## Notes

- Root cause: `src/utility.rs`, `one / (one + neg_x.exp())`: e^-x overflows for x < -709.78. For negative x, e^x / (1 + e^x) keeps the subnormal, as xsf `expit` does.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9403)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 1,000 points with x in [-760, -700] and 1,000 in [-700, 60]. 467 fail, all with x from -738.28 to -709.78.
- On the `expit` dataset (625 points, tolerance 1e-13) 11 points fail, x = -735 to -709.79, the same 11 as statrs `logistic`; the other 614 pass (list `EXPIT` in `crates/check-scirs2-special/src/expected.rs`).
- Nothing was sent to the crate's authors.
