# 267: scirs2-special loggamma_complex loses the result next to its zeros at 1 and 2

- **Crate / version:** scirs2-special 0.6.6 (`loggamma_complex(z)`, the principal branch of log Gamma; without default features)
- **Severity:** low (the relative error passes any limit next to z = 1 and 2, but the absolute error stays at 2e-15 to 4e-15, the rounding level of numbers near 10, as for findings 142 and 159)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** 66 of the 2,120 points of `reference/data/loggamma_complex.jsonl` (one complex number, tolerance 1e-13; list `LOGGAMMA_COMPLEX` in `crates/check-scirs2-special/src/expected.rs`):
  1. 56 points within 0.0142 of 1 or 2, off the real axis (on it the function uses the real `gammaln`, which is right). The error grows as the distance shrinks: 1e-13 at about 0.02 to 0.05, no correct digit in the real part from about 1e-8, none at all from about 1e-15.
  2. 10 points with y = +-5e-324 next to the poles 0, -1, -2 and -5 and at x = -1e10, up to 6.2e-5 off: the same points and values as xsf's (finding 269).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features && cargo add num-complex@=0.4.6
use num_complex::Complex64;
use scirs2_special::loggamma_complex;
fn main() {
    for (x, y) in [(1.5, 0.5), (1.0, 0.01), (1.0, 1e-5), (2.0, 1e-10), (1.0, 1e-15), (2.0, 1e-20), (2.0, 0.0), (-1.0, 5e-324)] {
        let w = loggamma_complex(Complex64::new(x, y));
        println!("loggamma({x} + {y:e}i) = {:e} {:e}i", w.re, w.im);
    }
}
```

Output:

```text
loggamma(1.5 + 5e-1i) = -2.3418634747034872e-1 3.4668961275397425e-2i
loggamma(1 + 1e-2i) = -8.224399770639934e-5 -5.771755984118065e-3i
loggamma(1 + 1e-5i) = -8.2247098021071e-11 -5.772156648614651e-6i
loggamma(2 + 1e-10i) = 1.7763568394002505e-15 4.227843350984673e-11i
loggamma(1 + 1e-15i) = 1.7763568394002505e-15 -5.772156649015331e-16i
loggamma(2 + 1e-20i) = 1.7763568394002505e-15 4.227843350984673e-21i
loggamma(2 + 0e0i) = 0e0 0e0i
loggamma(-1 + 5e-324i) = 7.444861895185625e2 -4.71238898038469e0i
```

## Expected

| Input z | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| 1.5 + 0.5i (right) | -0.23418634747034872 + 0.034668961275397425i | -0.23418634747034955 + 0.034668961275397564i | the same to 1e-14 |
| 1 + 0.01i | -8.224399770639934e-5 - 0.005771755984118065i | -8.224399770387167e-5 - 0.005771755984118057i | the same |
| 1 + 1e-5i | -8.2247098021071e-11 - 5.772156648614651e-6i | -8.224670333970553e-11 - 5.772156648614643e-6i | the same to 1e-15 |
| 2 + 1e-10i | 1.7763568394002505e-15 + 4.227843350984673e-11i | -3.2246703342411323e-21 + 4.227843350984672e-11i | the same |
| 1 + 1e-15i | 1.7763568394002505e-15 - 5.772156649015331e-16i | -8.224670334241133e-31 - 5.772156649015329e-16i | the same |
| 2 + 1e-20i | 1.7763568394002505e-15 + 4.227843350984673e-21i | -3.224670334241132e-41 + 4.227843350984671e-21i | the same |

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). Within 1/2 of z = 2 it is the Taylor series there (DLMF 5.7.3), and within 1/2 of 1 the same at z + 1 minus ln z. Next to a pole the logarithm of the sine is split, because the product in it has few digits below the smallest normal number.
All 2,120 points pass (66 failed), worst error 3.8e-14 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 2,500 points, half of them next to 1, 2 and the poles. The release is wrong at 934, the fix at none (worst 7.2e-15).

What changes for users: 0.12 instead of 0.15 microseconds. `gamma_complex` and `beta_complex` call it and stay right (1,500 random points, worst 1.8e-14 before and after).

## Notes

- **Root cause** (`src/gamma/complex.rs`, `loggamma_right`), read from the source: for |z| < 10 the function goes up to |z + n| >= 10, takes Stirling's series there (about 13) and subtracts the logarithm of the product, so the result carries the rounding of numbers near 13. A series in z - 1 and z - 2 next to the zeros, as SciPy and xsf have, keeps every digit.
- Arbiter: mpmath at 50 and at 100 digits rounds to the same double at every point (the generator checks it), and the route is tested against independent ones in `reference/tests/test_functions.py`: the recurrence with Stirling's series, mpmath's own reflection far to the left, and the series at 1, 2 and 0 (DLMF 5.7.3).
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(11801)`, the dataset's route at 50 digits): 4,000 points, 1,500 spread over |x|, |y| < 30, 1,000 over all sizes and 1,500 next to 1 and 2. 1,375 fail, all within 0.5 of 1 or 2 and all but 6 within 0.05; none of the other 2,495. SciPy and xsf 0.8.0 fail none.
- Nothing was sent to the crate's authors.
