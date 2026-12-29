# 154: scirs2-special hyp2f1 is silently wrong for z below -1 and near z = -1 and z = 1

- **Crate / version:** scirs2-special 0.6.6 (`hyp2f1`, real z; without default features)
- **Severity:** high (silently wrong answers at ordinary arguments: 2F1(0.25, 0.5; 6.7; -10) = 1.098, true 0.899)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** z < -1: every point of the scan below fails (661 of 661), as do 766 of 994 dataset points, usually by 10% or more. -1 <= z < 0: wrong for larger a and b near z = -1 (results off by many orders of magnitude, also in sign), fine above about -0.4. 0 < z < 1: digits are lost from about z = 0.5 and the answer is up to 100% off close to 1. z = 1 with a or b a negative integer and c <= a + b: an error, although the function is a polynomial there. No failure for 0 < z < 0.5 in the scan.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
use scirs2_special::hyp2f1;
fn main() {
    for (a, b, c, z) in [
        (0.25, 0.5, 6.7, -10.0),
        (8.0, 0.5, 6.7, -10.0),
        (3.398, 8.687, 4.952, -0.9884816019798298),
        (8.0, 1.0, 0.5, 0.9),
        (-0.5, 0.5, 15.0, -2.5),
        (1.7, -3.0, -1.5, 1.0),
        (0.5, 1.0, 1.5, 0.25),
    ] {
        println!("hyp2f1({a}, {b}, {c}, {z}) = {:?}", hyp2f1::<f64>(a, b, c, z).map_err(|e| e.to_string()));
    }
}
```

Output:

```text
hyp2f1(0.25, 0.5, 6.7, -10) = Ok(1.0976134208229844)
hyp2f1(8, 0.5, 6.7, -10) = Ok(0.7112120250402272)
hyp2f1(3.398, 8.687, 4.952, -0.9884816019798298) = Ok(-20807642949.28573)
hyp2f1(8, 1, 0.5, 0.9) = Ok(1479919518.837327)
hyp2f1(-0.5, 0.5, 15, -2.5) = Err("Domain error: c must not be zero or negative integer, got 0.0")
hyp2f1(1.7, -3, -1.5, 1) = Err("Domain error: Series diverges at z=1 when c <= a + b, got a=1.7, b=-3.0, c=-1.5")
hyp2f1(0.5, 1, 1.5, 0.25) = Ok(1.098612288668109)
```

## Expected

| Input (a, b, c, z) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 0.25, 0.5, 6.7, -10 | 1.0976134208229844 | 0.8985534751036426 | 0.8985534751036384 |
| 8, 0.5, 6.7, -10 | 0.7112120250402272 | 0.2756766219346128 | 0.2756766219346127 |
| 3.398, 8.687, 4.952, -0.98848... | -20807642949.28573 | 0.02262021432744841 | 0.022620214327448415 |
| 8, 1, 0.5, 0.9 | 1479919518.837327 | 1480674955.5708601 | 1480674955.5708604 |
| -0.5, 0.5, 15, -2.5 | error | 1.0395757349989811 | 1.0395757349989827 |
| 1.7, -3, -1.5, 1 | error | -22.528 | -22.528000000000006 |
| 0.5, 1, 1.5, 0.25 (right) | 1.098612288668109 | 1.0986122886681098 | 1.098612288668109 |

SciPy 1.18.1 agrees with mpmath within 1e-13 at every row, and so does the power series written out (DLMF 15.2.1; after the transformation DLMF 15.8.1 for z < 0) at 80 digits.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). The new private module `hyp2f1_kernel` works in double-double arithmetic (about 31 digits). Below -1/2, and below 0 where the series cancels, it goes to z / (z - 1) (Pfaff, DLMF 15.8.1), up to 3/4 it adds the power series, and above it uses the two series in 1 - z (DLMF 15.8.4).
Their coefficients have poles that cancel where c - a - b is a whole number. Within 1.5e-8 of one the function is computed at four values of b next to the one asked for and interpolated; the digits that the poles cost are there in double-double.
At z = 1 it is Gauss's formula (DLMF 15.4.20), and a polynomial for a or b = 0, -1, -2, ... at every z. The sum of the absolute terms is carried along: where the terms cancel so far that less than a double's digits would be left, the function returns an error.
All 5,648 points pass (1,637 failed), every one correctly rounded ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13106)`, mpmath at 60 digits and more): 5,500 cases, with a, b and c up to 60 in size and both signs, or positive and up to 800, z from -1e6 to 1, and c - a - b next to whole numbers. None of the values is wrong. At 64 of the 5,417 with a finite value the terms cancel too far and there is an error; at each the largest of a, b and c is about 30 or more in size.

What changes for users: a call takes 15 microseconds on average instead of 0.27, 1 to 40 by the argument. For z > 1 the function is complex and the release gave some real number; that is an error now, but for polynomials. Nothing else in the crate calls `hyp2f1`.

## Notes

- Root causes, read from `src/hypergeometric.rs` (`hyp2f1`, `hyp2f1_analytic_continuation`):
  1. **z < -1:** the connection formula in 1/z has the wrong coefficients. The code multiplies both terms by Gamma(c) Gamma(c - a - b) / (Gamma(c - a) Gamma(c - b)), the value at z = 1; DLMF 15.8.2 has Gamma(c) Gamma(b - a) / (Gamma(b) Gamma(c - a)) for the term in (-z)^-a and Gamma(c) Gamma(a - b) / (Gamma(a) Gamma(c - b)) for the one in (-z)^-b. It also has no treatment for a - b a whole number, where the inner calls fail with "c must not be zero or negative integer".
  2. **-1 <= z < 0:** the power series is summed directly, at most 499 terms. Its terms alternate and grow before they fall when a and b are large, so rounding is amplified, and at z = -1 they may not have fallen at all. The transformation z / (z - 1) (DLMF 15.8.1) avoids both.
  3. **0 < z < 1:** the series is cut after 199 terms and the partial sum returned as `Ok`, too few next to 1; nothing uses 1 - z (DLMF 15.8.4).
  4. **z = 1:** c <= a + b is refused before checking whether a or b is a negative integer.
- xsf `hyp2f1` is right at all but 3 dataset points, where it is off by up to 1.3e-13 (finding 151).
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9402)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 700 points for each of five ranges of z ((0.5, 1), (0, 0.5), 1 - 10^-U(1, 8), (-1, 0), -10^U(0, 6)), a, b uniform in [-1, 10] and c in [0.2, 16], keeping the 3,015 that satisfy the dataset's 400 2^-53 rule. 1,152 fail, 909 by more than 1e-6: 661 with z < -1 (all of them), 77 with z in (-1, 0) (67 below -0.5), none in (0, 0.5), 65 in (0.5, 0.9), 349 above 0.9.
- On the `hyp2f1` dataset (5,648 points, tolerance 1e-13) 1,637 points fail, 1,247 of them by more than 1e-6: 766 of 994 with z < -1, 165 of 259 at z = -1, 57 of 1,135 in (-1, 0), 642 of 2,701 in (0, 1) and 7 of 271 at z = 1 (list `HYP2F1` in `crates/check-scirs2-special/src/expected.rs`).
- Nothing was sent to the crate's authors.
