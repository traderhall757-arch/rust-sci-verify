# 266: scirs2-special faddeeva_complex has few or no correct digits from |z| = 4 and is NaN from about 27

- **Crate / version:** scirs2-special 0.6.6 (`faddeeva_complex(z)`, w(z) = exp(-z^2) erfc(-iz); without default features)
- **Severity:** high (silently wrong at ordinary input: `faddeeva_complex(0.25 + 6.5i)` is 0.0013 + 0.0124i instead of 0.0857 + 0.0032i, and `faddeeva_complex(20 + 30i)` is 1e201 in size instead of 0.016)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** 1,477 of the 1,755 points of `reference/data/faddeeva.jsonl` (the closed upper half plane, each part judged on its own; 1,395 of them are wrong as one complex number too) and 710 of the 1,223 of `reference/data/faddeeva_lower.jsonl` (below the real axis, judged as one complex number), tolerance 1e-13 (lists `FADDEEVA_COMPLEX` and `FADDEEVA_COMPLEX_LOWER` in `crates/check-scirs2-special/src/expected.rs`). Right for |z| below 2.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features && cargo add num-complex@=0.4.6
use num_complex::Complex64;
use scirs2_special::faddeeva_complex;
fn main() {
    for (x, y) in [(1.0, 1.0), (0.0, 3.5), (0.0, 5.0), (0.25, 6.5), (7.0, 3.0), (20.0, 30.0), (30.0, 1.0), (2.0, -3.0), (-0.1, -5.0), (6.5, -0.25), (30.0, -1.0)] {
        let w = faddeeva_complex(Complex64::new(x, y));
        println!("w({x} + {y}i) = {:e} {:e}i", w.re, w.im);
    }
}
```

Output:

```text
w(1 + 1i) = 3.0474420525691265e-1 2.0821893820283166e-1i
w(0 + 3.5i) = 1.552936556088943e-1 0e0i
w(0 + 5i) = 1.1070463773306866e-1 0e0i
w(0.25 + 6.5i) = 1.3496082596107988e-3 1.2400609581839847e-2i
w(7 + 3i) = 2.9795825445509235e-2 6.830654625190172e-2i
w(20 + 30i) = -1.0835856742460934e200 1.2226690096240355e201i
w(30 + 1i) = NaN NaNi
w(2 + -3i) = 2.5034730620415235e2 -1.5918785104830405e2i
w(-0.1 + -5i) = 7.703461553409158e10 -1.1997430529878925e11i
w(6.5 + -0.25i) = -3.4589811154212193e-3 8.772620511779208e-2i
w(30 + -1i) = NaN NaNi
```

## Expected

| Input z | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 1 + i (right) | 0.30474420525691265 + 0.20821893820283166i | 0.3047442052569126 + 0.20821893820283163i | the same to 1e-15 |
| 0.25 + 6.5i | 0.0013496082596107988 + 0.012400609581839847i | 0.08568581788507273 + 0.003221951976369186i | 0.08568581788507275 + 0.0032219519763691646i |
| 7 + 3i | 0.029795825445509235 + 0.06830654625190172i | 0.029795821949883398 + 0.06830654560357044i | the same to 1e-15 |
| 20 + 30i | -1.08e200 + 1.22e201i | 0.01302090842413885 + 0.008673934748446674i | the same to 1e-15 |
| 30 + i | NaN | 0.0006272253836101256 + 0.01879584239989071i | the same to 1e-15 |
| 6.5 - 0.25i | -0.0034589811154212193 + 0.08772620511779208i | -0.003458990300212574 + 0.08772622487633382i | the same to 1e-15 |
| 30 - i | NaN | -0.0006272253836101256 + 0.01879584239989071i | the same to 1e-15 |

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). The new private module `faddeeva` computes w itself: the trapezoidal rule with step sqrt(pi / 12) and 12 nodes on each side for the integral DLMF 7.7.2, with the residue of the pole at z (Chiarella and Reichel 1968, Hunter and Regan 1972, Al Azah and Chandler-Wilde 2021).
The nodes are the multiples of the step or the points between them, whichever lie further from the pole, and each part of w is formed by itself. Below the axis it is 2 e^(-z^2) - w(-z) (DLMF 7.4.3), with the rounding errors of z^2 carried along.
All 1,755 points of `faddeeva`, each part by itself, and 1,223 of `faddeeva_lower` pass (1,477 and 710 failed), worst error 7.7e-15 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 4,500 points, 3,000 of them in the upper half plane. The release is wrong at 2,798, the fix at none (worst 5.9e-15).

What changes for users: 0.11 instead of 0.29 microseconds. `voigt_profile` calls it and is right now (307 of 500 random points wrong or NaN before, none after, worst 2.1e-15; seed 13108). `erfc_complex`, `erfcx_complex` and `erf_complex` have code of their own and are unchanged (leads in `docs/status.md`).

## Notes

- **Root cause** (`src/erf.rs`, module `complex`), read from the source: the function multiplies exp(-z^2) by erfc(-iz) as they are.
  - From |z| = 4 erfc is 1 - erf with five terms of erf's asymptotic series: the series is good to 4 or 5 digits at |z| = 4 and 6 at |z| = 6, and where erfc is tiny the subtraction 1 - erf leaves only rounding, which exp(-z^2) then makes as large as e^(y^2 - x^2).
  - Between |z| = 2 and 4 erfc is 1 - erf with the power series, with the same cancellation, up to 8e-4.
  - exp(-z^2) overflows or erfc underflows for |x| or y above about 27: 0 times infinity, NaN.
  A sound method computes the scaled function directly, as the Faddeeva package (SciPy, xsf) does.
- Arbiter: mpmath at 50 and at 100 digits rounds to the same double at every point (the generator checks it), and the route is tested against independent ones in `reference/tests/test_functions.py`: Kummer's function, the Voigt integrals, the power series, `mpmath.erfc` with 900 digits.
- Off-grid (scratch scans, not committed, rule 6; the datasets' routes): Python `random.Random(11809)`, 3,000 points with x and y from -6 to 6, as one complex number: 0 of 269 fail for |z| < 2, 304 of 749 for |z| from 2 to 4 (57 by more than 1e-8) and 1,682 of 1,982 from 4 on (1,500 by more than 1e-8, the worst 5 times the value). `random.Random(11800)`, 2,200 points of the lower half plane out to |x| = 1e300: 1,647 fail. SciPy and xsf 0.8.0 fail none of either.
- xsf 0.8.0 `wofz` is right at every point of the three `faddeeva` datasets. Nothing was sent to the crate's authors.
