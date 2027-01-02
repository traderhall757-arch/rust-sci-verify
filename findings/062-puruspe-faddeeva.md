# 062: puruspe faddeeva loses the small part of w(z) near the real and imaginary axes

- **Crate / version:** puruspe 0.4.4 (`puruspe::faddeeva(re, im)`, the
  Faddeeva function w(z) = exp(-z^2) erfc(-iz), returned as its real and
  imaginary parts)
- **Severity:** high (silently wrong answers in one part: near the real
  axis the real part has few or no correct digits for |x| above about 26,
  sometimes with the wrong sign (`faddeeva(1e6, 1e-5)` has real part
  -4.5e-12 instead of 5.6e-18); near the imaginary axis the imaginary part
  is 0, or has the wrong sign and a huge size, for large y
  (`faddeeva(1e300, f64::MAX)` has imaginary part -4.4e284 instead of
  1.7e-317))
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** 434 of the 1,755 points of
  `reference/data/faddeeva.jsonl` (tolerance 1e-13 on each part; the grid
  is the closed upper half plane y >= 0). Another 254 points fail only
  because of the `dawson` that `faddeeva` calls (finding 061; they pass
  with the true Dawson integral in its place). Exact lists `FADDEEVA`
  (this finding) and `FADDEEVA_DAWSON` (finding 061) in
  `crates/check-puruspe/src/expected.rs`; the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md). Every failure,
  on the grid and off it (checklist step 4), is in one of these groups
  (the code is in "Root cause" below):
  1. **Near the real axis, |y| < 1e-8 |x|** (202 grid points): the real
     part is computed as exp(-x^2) + 2y (x Im w(x) - 1/sqrt(pi)). For
     large |x|, x Im w(x) is 1/sqrt(pi) (1 + 1/(2x^2) + ...), so the
     bracket subtracts two numbers that differ by only 1/(2x^2) of their size, and its
     relative error is about 2x^2 * 2^-53 even with an exact Im w(x):
     1.3e-13 at x = 26, 1.7e-10 at x = 1000, 4.6e-5 at x = 1e6, and every
     digit (the result 0 or a rounding-sized number of either sign) from
     about x = 7e7. On the grid it fails from |x| = 26 up (x = 27 happens
     to pass) wherever the y term, not exp(-x^2), carries the real part and
     the true real part is not far below the smallest normal double. At
     |x| = the largest double the imaginary part Im w(x) - 2xy exp(-x^2)
     is NaN: 2x overflows to an infinity and is multiplied by
     exp(-x^2) = 0 (with puruspe's `dawson` these points panic first,
     finding 061).
  2. **Near the imaginary axis, |x| < 1e-8 |y|** (230 grid points): the
     imaginary part is computed as 2x (1/sqrt(pi) - y erfcx(y)). For large
     y, y erfcx(y) is 1/sqrt(pi) (1 - 1/(2y^2) + ...), with the same
     cancellation: relative error about 2y^2 * 2^-53 (8.2e-13 at
     y = 100), the result 0 or a rounding-sized number from about
     y = 7e7 (true value
     x / (sqrt(pi) y^2)), and at the largest double, where erfcx(y) is a
     subnormal with few bits, -4.4e-16 * 2x instead of a value near 0
     (-4.4e284 at x = 1e300).
  3. **The largest double in both parts** (2 grid points, x = +-y = the
     largest double): the large-|z| branch divides 1/sqrt(pi) by
     x * (x / y) + y, which overflows, so both parts are 0 instead of
     1.57e-309 (relative error 0.07 under the subnormal rule). SciPy's
     `wofz` (the Faddeeva package, which puruspe ports) returns the same
     0, so the harness reports these two as "both wrong".

  Groups 1 and 2 come from two shortcuts at the top of `faddeeva`. SciPy's
  `wofz` is within 5.8e-14 at every grid point except group 3.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    // group 1: near the real axis, the real part
    println!("{:?}", puruspe::faddeeva(26.0, 1e-10)); // should be (8.364587832109241e-14, 0.021715685113052375)
    println!("{:?}", puruspe::faddeeva(1e3, 1e-300)); // should be (5.6419042983424736e-307, 0.0005641898656429712)
    println!("{:?}", puruspe::faddeeva(1e6, 1e-5)); // should be (5.641895835486026e-18, 5.641895835480384e-7)
    println!("{:?}", puruspe::faddeeva(1e10, 1.0)); // should be (5.6418958354775626e-21, 5.641895835477563e-11)
    // group 2: near the imaginary axis, the imaginary part
    println!("{:?}", puruspe::faddeeva(1e-300, 100.0)); // should be (0.005641613782989433, 5.641049762599319e-305)
    println!("{:?}", puruspe::faddeeva(0.01, 1e10)); // should be (5.641895835477563e-11, 5.641895835477563e-23)
    println!("{:?}", puruspe::faddeeva(1e300, f64::MAX)); // should be (3.138408733985445e-309, 1.745798e-317)
    // group 3: the largest double in both parts
    println!("{:?}", puruspe::faddeeva(f64::MAX, f64::MAX)); // should be (1.56920436699272e-309, 1.56920436699272e-309)
    // through dawson (finding 061): debug panics, release NaN
    println!("{:?}", puruspe::faddeeva(1e20, 1.0)); // should be (5.641895835477563e-41, 5.6418958354775626e-21)
}
```

Output (release): `(6.497783653138691e-11, 0.03419533716171888)`,
`(1.9137228004506568e-306, 0.0005641905404091566)`,
`(-4.530204260611015e-12, 5.641893570375432e-7)`,
`(-4.530227928345454e-7, 5.641893570363598e-11)`,
`(0.005641613782989433, 5.641049762594719e-305)`,
`(5.641895835477563e-11, 0.0)`,
`(3.138408733985445e-309, -4.4408920985006264e284)`, `(0.0, 0.0)`,
`(NaN, NaN)`. Debug mode prints the same first eight lines, then panics
at `src/dawson.rs:33:14` with "attempt to multiply with overflow".

The first four lines are also off because of finding 061 (`dawson(26)`
is 57% off, and so on). With the true Dawson integral in their place
(a copy of `faddeeva` with only `im_w_of_x` replaced) they are still
wrong: real parts `8.36458783211036e-14` (1.3e-13 off),
`5.64190429930278e-307` (1.7e-10), `5.642153411145046e-18` (4.6e-5) and
`0.0` (1.0), and `faddeeva(1e20, 1.0)` gives `0.0` instead of 5.6e-41.

## Expected

| Input (x, y) | Part | Crate | mpmath (true value) | SciPy | Rel. error | Group |
|---|---|---|---|---|---|---|
| (26, 1e-10) | re | 6.497783653138691e-11 | 8.364587832109241e-14 | 8.364587832109243e-14 | 7.8e2 (1.3e-13 with true dawson) | 1 |
| (1e3, 1e-300) | re | 1.9137228004506568e-306 | 5.6419042983424736e-307 | 5.641904298342474e-307 | 2.4 (1.7e-10) | 1 |
| (1e6, 1e-5) | re | -4.530204260611015e-12 | 5.641895835486026e-18 | 5.6418958354860246e-18 | 8.0e5 (4.6e-5) | 1 |
| (1e10, 1) | re | -4.530227928345454e-7 | 5.6418958354775626e-21 | 5.641895835477563e-21 | 8.0e13 (1.0) | 1 |
| (1e-300, 100) | im | 5.641049762594719e-305 | 5.641049762599319e-305 | 5.641049762599312e-305 | 8.2e-13 | 2 |
| (0.01, 1e10) | im | 0.0 | 5.641895835477563e-23 | 5.641895835477563e-23 | 1.0 | 2 |
| (1e300, max) | im | -4.4408920985006264e284 | 1.745798e-317 | 1.745798e-317 | 2.0e292 | 2 |
| (max, max) | re, im | 0.0 | 1.56920436699272e-309 | 0.0 | 7.1e-2 | 3 |

"max" is the largest double, 1.7976931348623157e308. Second opinion:
SciPy (`scipy.special.wofz`, the Faddeeva package) agrees with mpmath
within the tolerance at every row except group 3, where it is wrong in the
same way. Over the whole grid SciPy is within 5.8e-14 except at the two
group 3 points.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `puruspe = "=0.4.4"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits
   to round to the same double, and it did at all 1,755 points (no
   `unstable-reference` tag). The dataset's route is
   exp(-z^2) erfc(-iz) with extra digits for the smaller part off the axes,
   the asymptotic series for |z| >= 1e6 (mpmath's complex erfc is wrong
   around |z| = 1e100 and overflows beyond), exp(-x^2) and
   2/sqrt(pi) F(x) on the real axis and erfcx(y) on the imaginary axis.
   `reference/tests/test_functions.py` (added with this finding) tests it
   against Kummer's function M(1/2, 3/2, z^2) (a different mpmath
   algorithm) at five points, the Voigt integrals by quadrature at three,
   the Maclaurin series at four small z, the asymptotic series against the
   erfc route at five points with |z| between 1e3 and 1e6, the real-axis
   branch against the complex erfc, the first-order expansion in y at
   y = 1e-300 (x = 26 to 1e20, which tests the extra digits), the
   imaginary axis against erfcx, and the signs and the mirror symmetry
   w(-x + iy) = conj(w(x + iy)) at every grid point.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,949 random points (Python `random.Random(20261205)`;
   points where y underflowed to 0 were dropped): 1,000 with x uniform in
   [-8, 8] and y in [0, 8]; 1,000 with |x| = 10^u, u uniform in
   [-20, 308.25], and y = 10^v, v uniform in [-320, 308.25]; 1,000 near
   the real axis (|x| = 10^u, u in [0, 308.25], y = |x| 10^-t, t in
   [8, 330]); and 1,000 near the imaginary axis (the same with x and y
   swapped); random signs of x. Reference: the dataset's route at 50
   digits. puruspe from a debug build (as the harness runs it), panics
   caught, and a copy of `faddeeva` with the true Im w(x) in place of
   `im_w_of_x` (bit-identical to puruspe at every point when that is
   switched off). 2,299 fail, every one with |y| < 1e-8 |x| or
   |x| < 1e-8 |y|; none of the 1,029 other points fails (none of the
   uniform ones):
   - near the real axis, 947 of the 1,721 fail with the true Im w(x)
     (group 1; the smallest failing |x| was 70.4, on the grid 26; worst
     finite error 1.6e295, 342 NaN or panics, 17 with a negative real
     part); 752 more fail only through `dawson` (finding 061). 1,592 of
     these 1,699 failures are `dawson`'s panic for |x| >= 7.4e18 (the
     smallest panicking |x| was 8.1e18);
   - near the imaginary axis, 600 of the 1,199 fail (group 2; the smallest
     failing y was 31.7, on the grid 100; worst finite error 1.3e297).
   The points of both wedges that pass have the small part far below the
   smallest normal double, where the error is measured against that
   number.
5. **Root cause** (from the source, `src/faddeeva.rs` lines 51 to 76 and
   144 to 163):
   - Group 1: `return (e2 + y * 2. * (x * wi - INV_SQRT_PI), wi - 2. * x
     * y * e2);` with `wi = im_w_of_x(x)` (2 dawson(x) / sqrt(pi)) and
     `e2 = exp(-x^2)` (0 above |x| = 27). This is the first-order Taylor
     expansion w(x) + iy w'(x) with w' = -2zw + 2i/sqrt(pi), written so
     that Re w'(x) / 2 = x Im w(x) - 1/sqrt(pi) is formed by subtraction.
     A careful method would compute that difference without
     cancellation (for large |x| it is 1/(2 sqrt(pi) x^2) (1 + 3/(2x^2) +
     ...)), or leave these points to the general algorithms below.
     `2. * x * y * e2` is NaN when 2x overflows and e2 is 0.
   - Group 2: `return (wr, x * (2. * (INV_SQRT_PI - y * wr)));` with
     `wr = erfcx(y)`: the same first-order expansion around the imaginary
     axis, with the same cancellation in 1/sqrt(pi) - y erfcx(y)
     (= 1/(2 sqrt(pi) y^2) (1 - 3/(2y^2) + ...) for large y).
   - Group 3: `let denom = INV_SQRT_PI / (xya * xs + yabs);` with
     `xya = xs / yabs`: x^2/y + y overflows when both are near the
     largest double. Scaling both by 1/2 (or dividing first) avoids it.

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. Next to each axis the small part is a difference that cancels for large |z|. From 7 on, that difference is now its asymptotic series (DLMF 7.12.1). Where a part of z is above a quarter of the largest double, w is computed at z / 4. The rest of the function is unchanged. All points of `faddeeva` and `faddeeva_lower` pass (688 and 360 failed, with those of finding 061), worst 4.9e-14, and so do the 324 of `faddeeva_huge` ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)), where the release, which is not checked on that dataset, is wrong at 162, all with a part above 5e307.

Off the grid (scratch scan, not committed; Python `random.Random(13301)`, 1,500 points, mpmath, tolerance 1e-13): the release is wrong at 853, the fix at none. At one further point below the real axis, next to a zero of Re w, that part alone is off by 1.2e-12, while w as a complex number has all digits.

What changes for users: no measurable time off the axes, 51 instead of 46 nanoseconds on the real one.

## Notes

- puruspe's doc comment calls `faddeeva` a port of libcerf and the
  Faddeeva package. SciPy's `wofz`, built on the Faddeeva package, passes
  every group 1 and 2 point, so these points are not hard for a careful
  method.
- The absolute error of the small part is not small next to |w| either:
  at (1e10, 1) the true |w| is 5.6e-11 and the real part is off by 4.5e-7
  (by about 2.5e-16 with the true Dawson integral, still 4e-6 of |w|).
- **The lower half plane** (part 118, 2026-12-25). `faddeeva_lower` (1,223
  points, y < 0) judges w as one complex number, so a tiny real part that is
  wrong counts only when its error is large next to |w|. 360 points fail,
  every one next to the real axis (|y| < 1e-8 |x|): 318 only because of
  `dawson` (finding 061; list `FADDEEVA_LOWER_DAWSON`), and 42 because of group 1
  above (list `FADDEEVA_LOWER`), where 2y (x Im w(x) - 1/sqrt(pi)) carries an
  error of about |y| 1e-16 against |w| = 1/(sqrt(pi) |x|), so by that
  estimate from |x y| of a few hundred on (on the grid from 1e8). For example `faddeeva(1e10, -0.1)` has the real part 4.5e-8 where
  |w| is 5.6e-11. Group 2 has no failure by this measure. Off the grid (Python
  `random.Random(11800)`, 2,200 points): 825 fail, all with |y| < 1e-8 |x|, 825 of
  856 there and none of the other 1,344. SciPy and xsf 0.8.0 fail none.
