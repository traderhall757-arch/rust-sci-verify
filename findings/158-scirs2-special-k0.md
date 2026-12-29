# 158: scirs2-special k0 loses up to 9 digits between x = 4 and 14

- **Crate / version:** scirs2-special 0.6.6 (`k0`; without default features)
- **Severity:** low (relative errors of up to 9.2e-8, largest just above x = 8; infinity at the smallest subnormal x)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** x from about 3.6 to 13.7: below 8 the error grows to about 1.5e-9, jumps to 9.2e-8 just above 8 and falls to 1e-13 near 13.7. Also subnormal x below about 5e-314, as for xsf (finding 147): up to 3.9e-4 on the dataset, and +inf at 5e-324. Correct elsewhere.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
fn main() {
    for x in [1.0, 5.0, 8.0, 8.01, 10.0, 12.0, 20.0, 5e-324] {
        println!("k0({x:e}) = {:e}", scirs2_special::k0(x));
    }
}
```

Output:

```text
k0(1e0) = 4.210244382407083e-1
k0(5e0) = 3.6910983340341375e-3
k0(8e0) = 1.4647070520368288e-4
k0(8.01e0) = 1.4492526474653696e-4
k0(1e1) = 1.7780062310398583e-5
k0(1.2e1) = 2.200825397304631e-6
k0(2e1) = 5.741237815336524e-10
k0(5e-324) = inf
```

## Expected

| x | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 1 (right) | 0.4210244382407083 | 0.42102443824070834 | 0.42102443824070823 |
| 5 | 3.6910983340341375e-3 | 3.6910983340425942e-3 | 3.6910983340425942e-3 |
| 8 | 1.4647070520368288e-4 | 1.464707052228154e-4 | 1.4647070522281542e-4 |
| 8.01 | 1.4492526474653696e-4 | 1.4492527802269974e-4 | 1.4492527802269974e-4 |
| 10 | 1.7780062310398583e-5 | 1.778006231616765e-5 | 1.778006231616765e-5 |
| 12 | 2.200825397304631e-6 | 2.2008253973114916e-6 | 2.2008253973114916e-6 |
| 20 (right) | 5.741237815336524e-10 | 5.741237815336525e-10 | 5.741237815336524e-10 |
| 5e-324 | inf | 744.5560034370396 | inf |

SciPy 1.18.1 agrees with mpmath at every row but the last; the integral of e^(-x cosh t) (DLMF 10.32.9) at 80 digits, and -ln(x / 2) - gamma for the last row, round to the same doubles as mpmath's `besselk`.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). Up to x = 2 it is the power series (DLMF 10.31.2) with positive terms, which does not cancel there. Above it is the trapezoidal rule for the integral DLMF 10.32.9 after s = sqrt(2x) sinh(t / 2), whose integrand is e^(-s^2) over a square root: 21 terms with step 0.3 give every digit.
All 172 points pass (39 failed), worst error 5.3e-16 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 2,000 values of x from 1e-320 to 630. The release is wrong at 341, the fix at none (worst 7.7e-16).

What changes for users: the same time (39 nanoseconds). `k0e` and `k0_complex` on the real axis call it and are right now too (138 of 500 random points wrong before, each; seed 13108). `kv` of whole order from 2 on and `k1_prime` need `k1` as well, which is off by up to 1.7e-7 and unchanged (a lead in `docs/status.md`).

## Notes

- Root causes (`src/bessel/modified/mod.rs`, `k0`):
  1. **x <= 8:** the small-x series (DLMF 10.31.2) is the difference of two sums of size e^x, while K_0(x) is about e^-x, so rounding is amplified by about e^(2x) (up to 9e6 at x = 8).
  2. **x > 8:** the asymptotic series (DLMF 10.40.2) is used from x = 8, where its smallest term is still about e^(-2x) = 1e-7 relative; it reaches double precision only from about x = 17. The comment "Accurate to ~1e-14 for x >= 8" does not hold.
  3. **Smallest subnormals:** x / 2 is rounded before the log.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9406)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 3,000 points with x in [0, 30] and 1,000 with log10 x in [-320, 2.8]. 971 fail: 6 at subnormal x (up to 4.2e-7), 21 in (3.59, 4), 367 in [4, 8], 397 in (8, 12], 180 in (12, 13.71] and none above. Worst among normal x: 9.2e-8 at x = 8.008.
- On the `k0` dataset (172 points, tolerance 1e-13) 39 points fail: x = 4.5 to 13.5 and the two subnormals of finding 147 (list `K0` in `crates/check-scirs2-special/src/expected.rs`).
- Nothing was sent to the crate's authors.
