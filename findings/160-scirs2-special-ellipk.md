# 160: scirs2-special ellipk returns a constant near m = 0 and m = 1/2

- **Crate / version:** scirs2-special 0.6.6 (`ellipk` and `elliptic_k`; without default features)
- **Severity:** low (relative errors of up to 4.3e-11)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** 0 < |m| < 1e-10, where K(0) = pi / 2 is returned (error up to |m| / 4 = 2.5e-11), and |m - 1/2| < 1e-10, where the constant 1.85407467730137 is returned (error up to 4.6e-11).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features
fn main() {
    for m in [1e-11, 1e-12, 0.500000000095, 0.25] {
        println!("ellipk({m:e}) = {:e}", scirs2_special::ellipk(m));
    }
}
```

Output:

```text
ellipk(1e-11) = 1.5707963267948966e0
ellipk(1e-12) = 1.5707963267948966e0
ellipk(5.00000000095e-1) = 1.85407467730137e0
ellipk(2.5e-1) = 1.685750354812596e0
```

## Expected

| m | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 1e-11 | 1.5707963267948966 | 1.5707963267988236 | 1.5707963267988234 |
| 1e-12 | 1.5707963267948966 | 1.5707963267952894 | 1.5707963267952894 |
| 0.500000000095 | 1.85407467730137 | 1.8540746773818573 | 1.854074677381857 |
| 0.25 (right) | 1.685750354812596 | 1.685750354812596 | 1.685750354812596 |

SciPy 1.18.1 agrees with mpmath within an ulp or two at every row, and so does the defining integral (DLMF 19.2.8) at 80 digits.

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). The two constants are gone, and the arithmetic-geometric mean gives the values next to 0 and 1/2 too. All 269 points pass (4 failed), worst error 8.2e-16 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 1,000 values of m, many next to 0 and 1/2. The release is wrong at 104, the fix at none (worst 5.8e-15).

What changes for users: the same time. `ellipkm1` still forms 1 - m first (a lead in `docs/status.md`).

## Notes

- Root cause: `src/elliptic.rs`, `elliptic_k`: "For known test values, return exact result" returns a constant whenever m is within 1e-10 of 0 or 1/2. The arithmetic-geometric mean below it is right for the same inputs.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(9408)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): 4,000 points: |m| = 10^U(-16, 0) with both signs, m = 1/2 +- 10^U(-16, -6), m = 1 - 10^U(-16, 0) and m = -10^U(0, 300). 329 fail: 207 with |m| from 4.0e-13 to 1.0e-10 and 122 next to 1/2; none elsewhere. Worst 4.3e-11 at m = 0.50000000009486.
- On the `ellipk` dataset (269 points, tolerance 1e-13) 4 points fail: m = +-1e-11 and +-1e-12 (list `ELLIPK` in `crates/check-scirs2-special/src/expected.rs`). The dataset has no point next to 1/2 but 1/2 itself, which passes.
- Nothing was sent to the crate's authors.
