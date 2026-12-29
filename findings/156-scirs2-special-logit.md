# 156: scirs2-special logit loses relative accuracy near p = 1/2

- **Crate / version:** scirs2-special 0.6.6 (`logit`; without default features)
- **Severity:** low (the relative error reaches 0.5, but the absolute error stays at the rounding level of numbers near 1; the same as statrs `logit`, finding 142)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** p near 1/2: beyond 1e-13 for |p - 1/2| below about 3.8e-4, beyond 1e-6 below about 2.7e-11.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
fn main() {
    for p in [0.49999999999999994_f64, 0.500000000001, 0.50000001, 0.75] {
        println!("logit({p}) = {:e}", scirs2_special::logit(p).unwrap());
    }
}
```

Output:

```text
logit(0.49999999999999994) = -1.1102230246251565e-16
logit(0.500000000001) = 3.9999115131115144e-12
logit(0.50000001) = 4.000000028916877e-8
logit(0.75) = 1.0986122886681098e0
```

## Expected

| p | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 0.49999999999999994 | -1.1102230246251565e-16 | -2.220446049250313e-16 | -2.220446049250313e-16 |
| 0.500000000001 | 3.9999115131115144e-12 | 3.999911513119514e-12 | 3.999911513119514e-12 |
| 0.50000001 | 4.000000028916877e-8 | 4.000000020099038e-8 | 4.000000020099037e-8 |
| 0.75 | 1.0986122886681098 | 1.0986122886681098 | 1.0986122886681098 |

SciPy 1.18.1 agrees with mpmath within an ulp at every row.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). For p between 1/4 and 3/4 it is ln_1p((2p - 1) / (1 - p)), whose numerator has no rounding error. All 351 points pass (40 failed), worst error 2.7e-16 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 1,500 probabilities, 1,000 of them within 0.49 of 1/2 down to 1e-16. The release is wrong at 641, the fix at none.

What changes for users: 19 instead of 15 nanoseconds. `logit_array` calls `logit`.

## Notes

- Root cause: `src/utility.rs`, `(p / (one - p)).ln()`: the ratio is rounded before the log, as in statrs. The owner decided in part 72 that this avoidable loss counts (finding 142). xsf `logit` passes every point.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9404)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 3,000 points p = 1/2 +- d, d log-uniform in [5e-17, 0.4999]. 1,896 fail, the widest at |p - 1/2| = 3.8e-4; 279 by more than 1e-6, the widest at 2.7e-11; worst 0.5.
- On the `logit` dataset (351 points, tolerance 1e-13) 40 points fail, the same 40 as statrs `logit`; p = 0 and 1 give an error (a convention at a pole). List `LOGIT` in `crates/check-scirs2-special/src/expected.rs`.
- Nothing was sent to the crate's authors.
