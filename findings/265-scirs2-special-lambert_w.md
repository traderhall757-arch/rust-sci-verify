# 265: scirs2-special lambert_w returns another branch, stops too early, and is wrong for small and huge z

- **Crate / version:** scirs2-special 0.6.6 (`lambert_w(z, k, tol)` and `lambert_w_real(x, tol)`; without default features)
- **Severity:** high (silently wrong at ordinary input: `lambert_w(-0.5 - 0.25i, -1, 1e-8)` is W_1, -1.14 + 1.32i, instead of W_-1, -2.60 - 7.04i)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs**, with the tolerance 1e-8 that the documentation calls the default (SciPy's too): 929 of the 1,910 points of `reference/data/lambertw_near.jsonl`, 733 of the 1,821 of `reference/data/lambertw.jsonl` and, for `lambert_w_real`, 155 of the 300 of `reference/data/lambertw0.jsonl` (1e-13 each; lists `LAMBERT_W_NEAR`, `LAMBERT_W` and `LAMBERT_W_REAL` in `crates/check-scirs2-special/src/expected.rs`). Four groups:
  1. **k = -1 below the real axis within 0.3 of -1/e:** another branch, W_1 or W_0.
  2. **Small |z|:** the starting guess is returned as it is. For k = +-1 it can be 15% off from |z| of about 1e-7 down (`lambert_w(1e-20 + 1e-20i, 1, ..)` is -45.7 + 7.07i instead of -49.6 + 4.01i); for k = 0 a part of the result smaller than about 1e-16 of what the iteration sees is lost.
  3. **Too few digits elsewhere:** errors up to about 1e-8 at any z (`lambert_w_real(0.1, 1e-8)` is 2.7e-9 off).
  4. **|z| of 1e300 and more:** NaN, or the starting guess; `lambert_w_real(1e300, ..)` returns an error.

  A smaller `tol` helps only with group 3: with 1e-15 there are still 341, 691 and 109 wrong points, and the wrong branches stay.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-special@=0.6.6 --no-default-features && cargo add num-complex@=0.4.6
use num_complex::Complex64;
use scirs2_special::{lambert_w, lambert_w_real};
fn main() {
    let w = |k, x, y, tol| {
        let w = lambert_w(Complex64::new(x, y), k, tol).unwrap();
        println!("W_{k}({x:e} + {y:e}i), tol {tol:e} = {:e} {:e}i", w.re, w.im);
    };
    for tol in [1e-8, 1e-15] {
        w(-1, -0.5, -0.25, tol); // this is W_1
        w(-1, -0.25, -0.1, tol);
        w(0, 1.0, 1.0, tol);
        w(0, -1e-20, 1e-20, tol);
        w(1, 1e-20, 1e-20, tol);
    }
    for x in [1e-20, 0.1, 0.5] {
        println!("lambert_w_real({x:e}) = {:e}", lambert_w_real(x, 1e-8).unwrap());
    }
    println!("lambert_w_real(1e300) is an error: {}", lambert_w_real(1e300, 1e-8).is_err());
}
```

Output:

```text
W_-1(-5e-1 + -2.5e-1i), tol 1e-8 = -1.1392226208075606e0 1.3238723608730225e0i
W_-1(-2.5e-1 + -1e-1i), tol 1e-8 = -2.11194927513588e0 7.009741214680372e-1i
W_0(1e0 + 1e0i), tol 1e-8 = 6.569660692304297e-1 3.2545033941340906e-1i
W_0(-1e-20 + 1e-20i), tol 1e-8 = -1.000226796699121e-20 1e-20i
W_1(1e-20 + 1e-20i), tol 1e-8 = -4.570512826960094e1 7.0685834705770345e0i
W_-1(-5e-1 + -2.5e-1i), tol 1e-15 = -1.139222621241412e0 1.323872359087189e0i
W_-1(-2.5e-1 + -1e-1i), tol 1e-15 = -2.111949275097016e0 7.009741214949188e-1i
W_0(1e0 + 1e0i), tol 1e-15 = 6.569660692304363e-1 3.2545033941341506e-1i
W_0(-1e-20 + 1e-20i), tol 1e-15 = -1.000226796699121e-20 1e-20i
W_1(1e-20 + 1e-20i), tol 1e-15 = -4.570512826960094e1 7.0685834705770345e0i
lambert_w_real(1e-20) = 9.995650522090786e-21
lambert_w_real(1e-1) = 9.127652740611324e-2
lambert_w_real(5e-1) = 3.5173371124919606e-1
lambert_w_real(1e300) is an error: true
```

## Expected

| Input | Crate (tol 1e-8) | mpmath (true value) | SciPy |
|---|---|---|---|
| W_-1(-0.5 - 0.25i) | -1.1392226208075606 + 1.3238723608730225i | -2.5965603383316846 - 7.0368380942030955i | -2.596560338331684 - 7.0368380942030955i |
| W_-1(-0.25 - 0.1i) | -2.11194927513588 + 0.7009741214680372i | -3.3650596065981326 - 7.026861780667738i | the same |
| W_0(1 + i) (within 1e-13) | 0.6569660692304297 + 0.32545033941340906i | 0.6569660692304364 + 0.32545033941341506i | 0.6569660692304364 + 0.325450339413415i |
| W_0(-1e-20 + 1e-20i) | -1.000226796699121e-20 + 1e-20i | -1e-20 + 1e-20i | the same |
| W_1(1e-20 + 1e-20i) | -45.70512826960094 + 7.0685834705770345i | -49.61262553808743 + 4.007593503574554i | the same |
| W_0(0.1), `lambert_w_real` | 0.09127652740611324 | 0.09127652716086226 | the same |
| W_0(1e300), `lambert_w_real` | an error ("gives a complex result") | 684.2472086297608 | the same |

## Fix

Part 131 (2026-12-29), in [the scirs2-special patch](../fixes/scirs2-special/0001-Fix-2F1-the-Faddeeva-function-Fresnel-Lambert-W-K0-l.patch), held, not submitted (rule 8). First guesses closer to W: the branch-point series (DLMF 4.13.6) within 0.3 of -1/e, for W_1 below the real axis and W_-1 on and above it, Winitzki's approximation for |z| < 10, and ln z + 2 pi i k - ln(ln z + 2 pi i k) else.
Then Newton's method for w + ln w = ln z + 2 pi i k (Corless and others 1996), which stays on the branch and cannot overflow, Halley's for W_0, and next to -1/e Newton's method for u = W + 1 with e z + 1 formed from e as the sum of two numbers.
`tol` ends the iteration only where the next step would not matter, so that its default gives every digit. At infinity W has the imaginary part arg z + 2 pi k.
All 1,821 points of `lambertw`, 1,910 of `lambertw_near` and 300 of `lambertw0` pass (733, 929 and 155 failed), worst error 1.4e-15 ([reports/scirs2-special-fix-0.1.0.md](../reports/scirs2-special-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13107)`, mpmath at 50 digits or more, tolerance 1e-13): 4,560 points on nine branches. The release is wrong at 1,748, the fix at none (worst 6.6e-16).

What changes for users: 0.31 instead of 1.2 microseconds. `wright_omega` calls it and is wrong for another reason (a lead in `docs/status.md`).

## Notes

- **Root cause** (`src/lambert.rs`), read from the source:
  - Group 1: `initial_guess` uses -1 - p - p^2/3 for k = -1 on both sides of the real axis. That is W_-1 only above it; below it the same formula is W_1.
  - Groups 2 and 3: the loop stops when |w e^w - z| is below max(tol, 1e-15), or below tol max(|w|, 1). The first test is absolute, so for small |z| the guess passes at once; both measure the residual, not the step, so with tol = 1e-8 the last step is not taken.
  - Group 4: `z.ln()`, then `w -= w.ln().ln()`, two logarithms where the asymptotic formula has one, and complex divisions that square the modulus of the divisor (num-complex, as in finding 064).
- Arbiter: mpmath at 50 and at 100 digits rounds to the same double at every point (the generator checks it), and the route is tested against independent ones in `reference/tests/test_functions.py`: the defining equation, the range of each branch, the series at -1/e and at 0, and `mpmath.findroot`.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(11802)`, the dataset's route at 50 digits, the 5,320 points of finding 263): 3,563 fail, 593 of them with an error above 10%, among them 186 values of W_1 returned for k = -1. With tol = 1e-15 2,067 fail. SciPy fails 551, all but two next to -1/e, and xsf 0.8.0 fails 2.
- Nothing was sent to the crate's authors.
