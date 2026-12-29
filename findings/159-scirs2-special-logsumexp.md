# 159: scirs2-special logsumexp loses the result when it is close to 0

- **Crate / version:** scirs2-special 0.6.6 (`logsumexp`; without default features)
- **Severity:** low (the relative error reaches 1, but the absolute error stays at the rounding level of numbers near 1, as for findings 142 and 156)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** inputs whose largest element is close to 0 and far above the rest, so that the result is small: for [0, -d] beyond 1e-13 from d of about 7.2, beyond 1e-6 from about 23, and exactly 0 from about 37.4.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
fn main() {
    for d in [5.0, 30.0, 36.5, 40.0, 100.0] {
        let y = scirs2_special::logsumexp([0.0, -d].as_slice().into()).unwrap();
        println!("logsumexp([0, -{d}]) = {y:e}");
    }
}
```

Output:

```text
logsumexp([0, -5]) = 6.715348489117967e-3
logsumexp([0, -30]) = 9.348077867343381e-14
logsumexp([0, -36.5]) = 2.2204460492503128e-16
logsumexp([0, -40]) = 0e0
logsumexp([0, -100]) = 0e0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| [0, -5] (within 1e-13) | 6.715348489117967e-3 | 6.715348489118068e-3 | 6.715348489118068e-3 |
| [0, -30] | 9.348077867343381e-14 | 9.357622968839737e-14 | 9.357622968839737e-14 |
| [0, -36.5] | 2.2204460492503128e-16 | 1.4068617124461467e-16 | 1.4068617124461467e-16 |
| [0, -40] | 0 | 4.248354255291589e-18 | 4.248354255291589e-18 |
| [0, -100] | 0 | 3.720075976020836e-44 | 3.720075976020836e-44 |

SciPy 1.18.1 agrees with mpmath at every row, and so does log1p(e^-d) at 80 digits.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). The term of the largest element, which is 1, is left out of the sum, and the result is the maximum plus ln_1p of the others. All 296 points of `logsumexp` pass (8 failed), worst error 3.5e-15, and the 286 of `logsumexp_near_zero` ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 1,000 pairs [0, -d] with d up to 80. The release is wrong at 897, the fix at none.

What changes for users: the same time.

## Notes

- Root cause: `src/statistical.rs`, `logsumexp`: the largest element's own term, 1, is added to the others before the log, so 1 + s is rounded and small s is lost. Leaving it out and returning max + ln_1p(s) keeps it, as xsf and SciPy do.
- These points are not the ones the open question in `docs/status.md` is about (results that cancel to 0 between a nonzero maximum and the log); here the maximum is exactly 0 and a sound evaluation loses only a few ulps.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9407)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 3,000 pairs [0, -d] with d uniform in [0, 80]. 2,721 fail, all with d above 7.17; 2,080 by more than 1e-6, all with d above 23.1.
- On the `logsumexp` dataset (296 points, tolerance 1e-13) 8 points fail: [0, -30], [0, -36.5], [0, -40] and [0, -100] in both orders (list `LOGSUMEXP` in `crates/check-scirs2-special/src/expected.rs`).
- Nothing was sent to the crate's authors.
