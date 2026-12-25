# 151: xsf::hyp2f1 is off by up to 1e-12 near z = 1, for a or b above c + 1, and for large negative z

- **Crate / version:** xsf 0.8.0, found in 0.7.0 (`hyp2f1` with a real `z`)
- **Severity:** low (tiny inaccuracy: relative errors of 1.0e-13 to 1.3e-13 on the dataset and up to 1.0e-12 in the scans below, where a sound evaluation stays below 4.4e-14)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** scattered points, not whole regions. In the scans below (a, b in [-1, 10], c in [0.2, 16]): z within 1.8e-4 of 1 with c - a - b between 3.2 and 4.5 (21 of 1,161 points, worst 2.5e-13); z from about -100 to -7.4e5, mostly with a or b above c + 1 (47 of 2,387 points with z < -1, 43 of them so, worst 1.0e-12); 0.5 < z < 1 with a or b above c + 1 (1 of 2,354, 1.7e-13). None for -1 < z < 0.5 (4,884 points).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add xsf@=0.7.0
fn main() {
    for (a, b, c, z) in [
        (-0.5, 0.5, 3.5, 0.999999),
        (-0.5, 8.0, 3.5, 0.85),
        (0.25, 8.0, 3.5, 0.95),
        (3.705, 1.043, 8.661, 0.9999986468437493),
        (5.852, 8.8, 0.79, -13867.6833),
        (8.356, 3.752, 2.192, -383.0802),
    ] {
        println!("hyp2f1({a}, {b}, {c}, {z}) = {:e}", xsf::hyp2f1(a, b, c, z));
    }
}
```

Output:

```text
hyp2f1(-0.5, 0.5, 3.5, 0.999999) = 9.20388564770304e-1
hyp2f1(-0.5, 8, 3.5, 0.85) = -6.580426488031759e0
hyp2f1(0.25, 8, 3.5, 0.95) = 5.593373656685096e3
hyp2f1(3.705, 1.043, 8.661, 0.9999986468437493) = 1.998224418798205e0
hyp2f1(5.852, 8.8, 0.79, -13867.6833) = 4.0417167440563325e-28
hyp2f1(8.356, 3.752, 2.192, -383.0802) = 1.2573658974183013e-13
```

## Expected

| Input (a, b, c, z) | Crate | mpmath (true value) | SciPy | Crate's error |
|---|---|---|---|---|
| -0.5, 0.5, 3.5, 0.999999 | 0.920388564770304 | 0.920388564770209 | 0.920388564770304 | 1.0e-13 |
| -0.5, 8, 3.5, 0.85 | -6.580426488031759 | -6.580426488030923 | -6.580426488031759 | 1.3e-13 |
| 0.25, 8, 3.5, 0.95 | 5593.373656685096 | 5593.37365668578 | 5593.373656685096 | 1.2e-13 |
| 3.705, 1.043, 8.661, 0.9999986468437493 | 1.998224418798205 | 1.9982244187987037 | 1.998224418798205 | 2.5e-13 |
| 5.852, 8.8, 0.79, -13867.6833 | 4.0417167440563325e-28 | 4.041716744052315e-28 | 4.0417167440563325e-28 | 9.9e-13 |
| 8.356, 3.752, 2.192, -383.0802 | 1.2573658974183013e-13 | 1.2573658974171687e-13 | 1.2573658974183013e-13 | 9.0e-13 |

SciPy 1.18.1 gives the same wrong doubles (xsf is a translation of SciPy's own code), so the second opinion is a second route: at all six inputs the transformations and connection formulas written out in `reference/rsv_reference/functions.py` (`_hyp2f1_routes`: DLMF 15.2.1, 15.8.1, 15.8.4, 15.8.10, without mpmath's `hyp2f1`), at 60 digits, round to the same double as mpmath's `hyp2f1`.

## Notes

- Root cause (`src/xsf/cephes/hyp2f1.rs`, Cephes's algorithm): the code accepts any path whose own error estimate is below `HYP2F1_ETHRESH = 1e-12` (line 30), so errors between 1e-13 and 1e-12 are within its design.
  - **z next to 1** (rows 1 and 4): `hyt2f1` tries the power series first (from line 293), and `hys2f1_series` stops at the first term below 2^-53 of the sum. There the terms fall only like k^-(c-a-b+1), so the tail left out is about k / (c - a - b) times the last term. The same series in Python doubles stops after 3,102 terms (row 1) with an error of 1.0e-13, and after 8,592 terms (row 4) with 2.5e-13: the crate's errors. The formula in 1 - z (DLMF 15.8.4), which the crate uses only when the series fails, converges in a few terms there.
  - **a or b above c + 1** (rows 2 and 3): `hys2f1` switches to a recurrence in a (`hyp2f1ra`) whenever |a| > |c| + 1, and its steps divide by 1 - z and cancel. The plain power series has only an error of 1.3e-16 (row 2) and 1.5e-15 (row 3) in Python doubles.
  - **z < -1** (rows 5 and 6): not traced step by step. 43 of the 47 failing points there also have a or b above c + 1, and the paths for z < -1 call the same `hys2f1`, so the recurrence is the lead.
- On the `hyp2f1` dataset (part 93: 5,648 points; tolerance 1e-13, with a rule that keeps only points where a standard evaluation loses at most 400 2^-53 = 4.4e-14) 3 points fail, all listed in `HYP2F1` in `crates/check-xsf/src/expected.rs`.
- The dataset's mpmath route is tested in `reference/tests/test_functions.py` against the formulas above, Euler's integral (DLMF 15.6.1), closed forms and Gauss's theorem.
- Off-grid (scratch scans, not committed, rule 6): Python `random.Random(93)`, 2,500 points for each of five ranges of z ((0.5, 1), (0, 0.5), 1 - 10^-U(1, 8), (-1, 0), -10^U(0, 6)), with a, b uniform in [-1, 10] and c in [0.2, 16], rounded to 3 decimals, keeping the points that satisfy the dataset's 400 2^-53 rule. SciPy fails at 404 of the kept points, xsf at 69.
- Part 63's spot check passed this row: its allowance was max(1e-13, 2 kappa 2^-53) and its 54 cases had none of these inputs.
- No patch is written here.
- **xsf 0.8.0** (part 147, 2026-12-25): fixed only in part. The output and the table above are those of 0.7.0. In 0.8.0 rows 1 to 4 print the same digits, and the same 3 points of the dataset fail; rows 5 and 6 (z < -1) are right now (4.0417167440523165e-28 and 1.257365897417162e-13).
  Off-grid (scratch scan, not committed, rule 6; Python `random.Random(14716)`, 700 points for each range, a, b and c as above): z = -10^U(0, 6): 0.7.0 fails 7 (worst 9.2e-13), 0.8.0 fails 4 (worst 2.0e-13); z = 1 - 10^U(-6, -2): both fail the same number, 16, by at most 2.7e-13. This scan does not leave out points by the 400 2^-53 rule.
