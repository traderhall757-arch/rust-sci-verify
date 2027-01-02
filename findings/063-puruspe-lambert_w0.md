# 063: puruspe lambert_w0 is wrong near 0 (a constant -1.04e-17 below about 3e-17); lambert_w0 and lambert_wm1 lose digits near -1/e and return -1 just below it; the sp_ versions keep only 24 bits

- **Crate / version:** puruspe 0.4.4, which re-exports the `lambert_w` crate
  1.2.34 (`Cargo.lock`): `puruspe::lambert_w0(x)`, the principal branch
  W0 of the Lambert W function (the w >= -1 with w e^w = x),
  `puruspe::lambert_wm1(x)`, the secondary real branch W-1 (the w <= -1,
  for -1/e <= x < 0), and their "single precision on f64" versions
  `puruspe::sp_lambert_w0` and `puruspe::sp_lambert_wm1`
- **Severity:** high (silently wrong answers, with the wrong sign for
  positive x: `lambert_w0(1e-20)` is -1.04e-17 instead of 1e-20,
  `lambert_w0(1e-12)` is 5.6e-5 off, and every |x| below about 3e-17
  gives the same -1.04e-17)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** on `reference/data/lambertw0.jsonl` (300 points,
  tolerance 1e-13): `lambert_w0` fails 113, `sp_lambert_w0` 294 (every
  point but x = 0 and the five where both return NaN below -1/e). On
  `reference/data/lambertwm1.jsonl` (106 points): `lambert_wm1` fails 18,
  `sp_lambert_wm1` 99 (every point inside -1/e <= x < 0, and the double
  nearest -1/e). One exact list per function in
  `crates/check-puruspe/src/expected.rs` (`LAMBERT_W0`, `SP_LAMBERT_W0`,
  `LAMBERT_WM1`, `SP_LAMBERT_WM1`); the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md). Groups, by
  cause (the code is in "Root cause" below):
  1. **Near 0, `lambert_w0` only** (95 grid points: every nonzero grid
     |x| up to 1e-5, and x = -1e-4): the code works with zc = x + 1/e,
     which is close to 0.368 there, so x's own digits are lost in
     steps of 5.6e-17 (the spacing of doubles near 0.368). The result
     carries an absolute error of a few times 1e-17, so its relative error
     is about 1e-17 / |x|: 8e-13 at x = -1e-4, 2.1e-7 at -1e-10, 5.6e-5 at
     1e-12, and for |x| below about 3e-17 every input lands on the same zc
     and returns -1.0418799310537393e-17 (wrong sign for positive x; `x = 0`
     itself is special-cased and right). `sp_lambert_w0` does the same and
     returns -3.795562319921254e-17 there.
  2. **Within about 2e-8 of -1/e, `lambert_w0` and `lambert_wm1`** (17
     grid points each: the doubles 1 to 1024 steps above -1/e and the
     doubles nearest -1/e + 10^-k for k = 8..16): zc is formed with the
     constant `NEG_INV_E` = -0.36787944117144233, which is 1.24e-17 below
     the true -1/e, so the code evaluates W at x + 1.24e-17 instead of x.
     W changes very fast near -1/e (W is about -1 +- sqrt(2e (x + 1/e))),
     so the shift costs 2.1e-9 relative at the double just above -1/e and
     1.5e-13 at -1/e + 1e-8. `lambert_wm1` fails at the same 17
     points, with errors of the same size.
  3. **The double nearest -1/e** (one point in each of the four
     functions): x = -0.36787944117144233 is below the true -1/e, where W
     has no real value (the dataset tags it pole), but all four return
     exactly -1.0 because the code compares x with the same rounded
     constant (`z == NEG_INV_E`). A finite value at a pole point is "crate
     wrong" by the project's conventions. The true -1/e is not a double,
     so this is the input closest to the branch point; NaN would be right.
  4. **`sp_lambert_w0` and `sp_lambert_wm1` keep only 24 bits** (every
     point of both datasets but x = 0): the crate documents them as "24 bits
     of accuracy", single-precision approximations evaluated in f64. Their
     relative error is 3.3e-11 to 6.2e-8 on the grid (worst near -1/e); 1e-13
     is the tolerance of the function, whatever the crate's documentation
     promises (`docs/conventions.md`). This is a documented limitation, not
     a coding error, but a user who reads only the signature gets an f64
     that is right to about 7 digits. Groups 1 and 3 also apply to them.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    // group 1: near 0, x + 1/e loses x's digits
    println!("{:?}", puruspe::lambert_w0(1e-20)); // should be 1e-20
    println!("{:?}", puruspe::lambert_w0(5e-324)); // should be 5e-324
    println!("{:?}", puruspe::lambert_w0(-1e-10)); // should be -1.0000000001000001e-10
    println!("{:?}", puruspe::lambert_w0(1e-12)); // should be 9.99999999999e-13
    println!("{:?}", puruspe::lambert_w0(-1e-4)); // should be -0.00010001000150026672
    // group 2: within about 2e-8 of -1/e
    let x = -0.3678794411714423; // the double just above -1/e
    println!("{:?}", puruspe::lambert_w0(x)); // should be -0.9999999846957459
    println!("{:?}", puruspe::lambert_wm1(x)); // should be -1.0000000153042543
    // group 3: the double nearest -1/e is below -1/e: no real value
    println!("{:?}", puruspe::lambert_w0(-0.36787944117144233)); // should be NaN
    println!("{:?}", puruspe::lambert_wm1(-0.36787944117144233)); // should be NaN
    // group 4: the single-precision versions (documented: 24 bits)
    println!("{:?}", puruspe::sp_lambert_w0(1.0)); // should be 0.5671432904097838
    println!("{:?}", puruspe::sp_lambert_wm1(-1e-300)); // should be -697.3227762954601
    println!("{:?}", puruspe::sp_lambert_w0(1e-300)); // should be 1e-300
}
```

Output (puruspe 0.4.4, lambert_w 1.2.34, Rust 1.97.0, debug build):

```
-1.0418799310537393e-17
-1.0418799310537393e-17
-1.0000002130362144e-10
9.999442638262756e-13
-0.00010001000150018566
-0.9999999826278985
-1.0000000173721015
-1.0
-1.0
0.5671433162228112
-697.3227434045646
-3.795562319921254e-17
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| `lambert_w0(1e-20)` | -1.0418799310537393e-17 | 1e-20 | 1e-20 |
| `lambert_w0(5e-324)` | -1.0418799310537393e-17 | 5e-324 | 5e-324 |
| `lambert_w0(-1e-10)` | -1.0000002130362144e-10 | -1.0000000001000001e-10 | -1.0000000001000001e-10 |
| `lambert_w0(1e-12)` | 9.999442638262756e-13 | 9.99999999999e-13 | 9.99999999999e-13 |
| `lambert_w0(-1e-4)` | -0.00010001000150018566 | -0.00010001000150026672 | -0.00010001000150026672 |
| `lambert_w0(-0.3678794411714423)` | -0.9999999826278985 | -0.9999999846957459 | -0.9999999875524939 (also wrong) |
| `lambert_wm1(-0.3678794411714423)` | -1.0000000173721015 | -1.0000000153042543 | -1.0000000000000002 (also wrong) |
| `lambert_w0(-0.36787944117144233)` | -1.0 | no real value (x < -1/e) | NaN |
| `lambert_wm1(-0.36787944117144233)` | -1.0 | no real value (x < -1/e) | NaN |
| `sp_lambert_w0(1.0)` | 0.5671433162228112 | 0.5671432904097838 | 0.5671432904097838 |
| `sp_lambert_wm1(-1e-300)` | -697.3227434045646 | -697.3227762954601 | -697.3227762954601 |
| `sp_lambert_w0(1e-300)` | -3.795562319921254e-17 | 1e-300 | 1e-300 |

The mpmath values are `mpmath.lambertw` at 50 and 100 digits (they
agree). Near 0, W0(x) = x - x^2 + 3x^3/2 - ... (so W0(1e-20) is 1e-20 to
every digit of a double). Where SciPy is also wrong (the two rows near
-1/e) the second opinion is a second mpmath route: the root of
w e^w = x found by `mpmath.findroot` at 60 digits, which agrees to 40
digits (`reference/tests/test_functions.py`); `mpmath.mpf(-0.36787944117144233)
< -1/mpmath.e` at 60 digits for group 3.

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. puruspe re-exports the functions of the lambert_w crate, which has its own authors, so the fix is a new module `lambert` of puruspe in front of them: the series in sqrt(2 (e x + 1)) (DLMF 4.13.6) within 1e-3 of -1/e, with -1/e held as the sum of two doubles, the Maclaurin series of W_0 (DLMF 4.13.5) for |x| < 0.02, and the crate's function everywhere else, where it is right to 4e-15. Below -1/e, and so at the double -0.36787944117144233, the answer is NaN. A newer lambert_w would not help: 2.0.5 has the same fault (finding [264](264-special-lambert_w.md)).

`sp_lambert_w0` and `sp_lambert_wm1` are now the same functions, so that no one gets 7 digits from a function that takes and returns doubles; their signatures stay. All points of `lambertw0` and `lambertwm1` pass for the four functions (113, 294, 18 and 99 failed), worst 6.6e-16 ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13301)`, mpmath, tolerance 1e-13): 995 points of `lambert_w0`, where the release is wrong at 317, and 994 of `lambert_wm1`, 107. The fix is wrong at none.

What changes for users: 11 instead of 9 nanoseconds for `lambert_w0`, 14 instead of 12 for `lambert_wm1`, and 11 and 14 instead of 6 and 8 for the `sp_` versions. Two assertions of puruspe's own tests asked for -1 at -0.36787944117144233 and now ask for NaN.

## Notes

**Root cause** (lambert_w 1.2.34, `src/dw0c.rs` and `src/dwm1c.rs`,
Fukushima's piecewise minimax rational approximations of W in terms of
sqrt(x + 1/e) and of ln(-x)):

```rust
pub fn lambert_w0(z: f64) -> f64 {
    let zc = z - NEG_INV_E;           // NEG_INV_E = -0.36787944117144233
    if z < NEG_INV_E { f64::NAN }
    else if z == NEG_INV_E { -1.0 }   // group 3
    else if z == 0.0 { 0.0 }
    else if zc <= 2.549_893_906_503_473_571_6 {
        rational_function(sqrt(zc), [...], [...])   // groups 1 and 2
    } ...
```

- Group 1: for small |x| the first interval evaluates a rational function
  of sqrt(zc) with zc = x + 1/e rounded to a double near 0.368, so the
  result's absolute error is at least the rounding of zc (up to 2.8e-17)
  plus the approximation's own absolute error (it gives -1.04e-17 at the
  zc of x = 0). Nothing switches to the Maclaurin series W0(x) = x - x^2 +
  ... for small |x|. `lambert_wm1` has no such problem: away from -1/e its
  intervals use -x / (1/sqrt(e) + sqrt(x + 1/e)) and ln(-x), which keep
  x's digits.
- Group 2: x + 1/e near the branch point is formed with the rounded
  constant, 1.24e-17 below -1/e, an error that the subtraction then keeps
  exactly (Sterbenz's lemma). Carrying -1/e as two doubles
  (-0.36787944117144233 and its remainder +1.2428753672788363e-17) would
  make zc right to an ulp, and the dataset's tolerance reason relies on
  exactly that.
- Group 3: `z == NEG_INV_E` returns -1 for an input that is below the
  branch point.
- Group 4: `src/sw0.rs` and `src/swm1.rs` use the 24-bit coefficient sets
  of the same paper; the doc comments say "24 bits of accuracy".
- Source: the paper the crate cites, T. Fukushima, "Precise and fast
  computation of Lambert W function by piecewise minimax rational function
  approximation with variable transformation" (2020); the crate is MIT OR
  Apache-2.0.

**Checklist** (findings/README.md):

1. Reproduced in a fresh `cargo new` project with `puruspe = "=0.4.4"`
   (the program and output above).
2. Arbiter: `mpmath.lambertw` at 50 and 100 digits agrees at every point
   (no point tagged unstable). Its route is tested against independent ones
   in `reference/tests/test_functions.py`: the defining equation w e^w = x
   with the right branch (w >= -1 or w <= -1), the branch point series
   W = -1 + p - p^2/3 + 11p^3/72 - ..., the Maclaurin series near 0 and
   `mpmath.findroot` on w e^w = x.
3. Second opinion: SciPy agrees with mpmath to within 1e-16 at every
   table row except the two near -1/e, where SciPy is also wrong (on the
   grid up to 7.4e-5 for W-1 near -1/e, and -inf at x = -5e-324) and the
   findroot route agrees with mpmath.
4. Off the grid (seed 20261206, 3,990 random x: a quarter log-uniform in
   |x| from 1e-320 to 1e-3, a quarter at -1/e + 10^u for u uniform in
   (-17, -1), a quarter uniform in (-0.36, 10), a quarter log-uniform from
   1e-3 to 1e308): `lambert_w0` failed every one of the 1,005 with
   |x| < 1e-4 and the 406 within 1e-10 of -1/e, 144 of the 504 between
   1e-10 and 0.008 from it (all within 2e-8), and none of the 2,075 others
   (worst 7.8e-14). `lambert_wm1` on the 1,536 negative ones: the same
   branch point failures, none elsewhere (worst 7.2e-16). A second scan
   (seed 20261208, 2,000 x log-uniform in |x| from 1e-6 to 1e-2) bounds
   group 1: every |x| below 4.8e-6 fails, some up to 9.7e-4, none above.
   `sp_lambert_w0` and `sp_lambert_wm1` failed every random point (worst
   6.2e-8 away from 0).
5. Root cause from the source, above. Severity high by the template's rule
   (silently wrong answers, with the wrong sign near 0).
