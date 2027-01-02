# 064: puruspe lambert_w (complex, any branch) returns NaN or its rough starting guess for |z| above about 2e151

- **Crate / version:** puruspe 0.4.4, which re-exports the `lambert_w` crate
  1.2.34 (`Cargo.lock`): `puruspe::lambert_w(k, re, im)`, branch k of the
  complex Lambert W function (the w on branch k with w e^w = z,
  z = re + i im), returned as (Re w, Im w)
- **Severity:** medium (silently wrong answers just above the threshold:
  `lambert_w(0, -4.6866146832034013e151, -6.2735095911643776e150)` is
  (343.388, -2.99991) instead of (343.405, -2.99979); NaN in one or both
  parts for larger |z|)
  Was high until part 124 (2026-12-26): |z| above 1.7e151 is needed. A scan of
  45,000 z of size 3 to 1e150 on the three branches (part 124) finds no error.
  Small z has a fault of its own, finding 263, which stays high (rule in
  [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** 642 of the 1,821 points of
  `reference/data/lambertw.jsonl` (branches k = -1, 0, 1, tolerance 1e-13
  on each part): every point with |x| or |y| >= 1e300, 214 on each branch.
  Every other point passes (worst 4.2e-16), including points where one
  part is tiny compared to the other. One exact list, `LAMBERT_W`, in
  `crates/check-puruspe/src/expected.rs`; the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md). On the grid all
  642 give NaN: 623 in both parts, 19 (k = 0, x = 1e300, |y| <= 100) only
  in the real part, with an imaginary part that is 1.2e-5 off or right
  by chance. Off the grid (checklist step 4) the threshold lies between
  1.7e151 and 4.7e151, depending on the branch and the angle of z, and
  just above it the result is the iteration's starting guess (4.9e-5 off).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    // lambert_w(k, re, im) returns (re, im) of W_k(re + i im)
    println!("{:?}", puruspe::lambert_w(0, 1e300, 0.0)); // should be (684.2472086297608, 0.0)
    println!("{:?}", puruspe::lambert_w(0, 1e300, 1.0)); // should be (684.2472086297608, 9.985406726398788e-301)
    println!("{:?}", puruspe::lambert_w(1, -1e300, 1e100)); // should be (684.2471141926713, 9.411024988431352)
    println!("{:?}", puruspe::lambert_w(-1, 1e100, -1e300)); // should be (684.2471430465628, -7.842520603709221)
    // off the grid: just above the threshold the iteration stops at its starting guess
    println!("{:?}", puruspe::lambert_w(0, -4.6866146832034013e151, -6.2735095911643776e150)); // should be (343.40499086151857, -2.999788337144971)
    // just below it the answer is right
    println!("{:?}", puruspe::lambert_w(0, 1e151, 1e151)); // should be (342.2015202099863, 0.7831097213303022)
}
```

Output (puruspe 0.4.4, lambert_w 1.2.34, num-complex 0.4.6, Rust 1.97.0,
debug build):

```
(NaN, 0.0)
(NaN, 9.985523517269892e-301)
(NaN, NaN)
(NaN, NaN)
(343.3881317483506, -2.9999093623269437)
(342.2015202099863, 0.7831097213303023)
```

## Expected

| Input (k, re, im) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (0, 1e300, 0) | (NaN, 0.0) | (684.2472086297608, 0) | (684.2472086297608, 0) |
| (0, 1e300, 1) | (NaN, 9.985523517269892e-301) | (684.2472086297608, 9.985406726398788e-301) | (684.2472086297608, 2.991241687687995e-300) (also wrong) |
| (1, -1e300, 1e100) | (NaN, NaN) | (684.2471141926713, 9.411024988431352) | (684.2471141926713, 9.411024988431352) |
| (-1, 1e100, -1e300) | (NaN, NaN) | (684.2471430465628, -7.842520603709221) | (684.2471430465628, -7.842520603709221) |
| (0, -4.6866146832034013e151, -6.2735095911643776e150) | (343.3881317483506, -2.9999093623269437) | (343.40499086151857, -2.999788337144971) | (343.40499086151857, -2.999788337144971) |

The mpmath values are `mpmath.lambertw` on branch k at 50 and 100 digits
plus the extra digits the smaller part needs (they agree); SciPy uses the
same branches. Where SciPy is also wrong (its imaginary part near the
real axis on branch 0 for x = 1e8, 1e20, 1e300 and the largest double:
40 grid points), the second
opinion is the first-order expansion Im W0(x + iy) = y W0(x) / (x (1 +
W0(x))) + O(y^2), which agrees with mpmath to 40 digits
(`reference/tests/test_functions.py`).

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. The complex function is a new one in puruspe's module `lambert`, the method of our scirs2-special patch (finding [265](265-scirs2-special-lambert_w.md)): Newton's method for w + ln w = ln z + 2 pi i k (Corless and others, Adv. Comput. Math. 5 (1996) 329-359), which cannot overflow. All points of `lambertw` pass (642 failed), worst 3.6e-16 ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)). Finding [263](263-puruspe-lambert_w-branches.md) has the rest.

## Notes

**Root cause** (lambert_w 1.2.34, `src/all_complex_branches.rs`, and
num-complex 0.4.6, `impl Div for Complex`): the Halley step is

```rust
w -= d_two * (w + d_one) * (w * ew - z)
    / (ew * (w * w + d_two * w + d_two) + (w + d_two) * z);
```

Its divisor is about 2 (w + 2) z, so roughly 700 |z| when |z| is near
1e151 (|w| is then about 345). num-complex divides by forming the squared
modulus of the divisor, `re * re + im * im`, which overflows to +inf once
the divisor's modulus passes about 1.3e154, that is once |z| passes about
2e151. The quotient is then 0 (a finite numerator over +inf), so the
first step changes nothing, the loop's stopping test sees no change and
the function returns its starting guess ln z + 2 pi i k - ln(ln z + 2 pi i
k), about 5e-5 off; for larger |z| the numerator overflows too and
inf / inf or 0 * inf gives NaN. Dividing with Smith's algorithm (or
scaling z and w e^w down before the step) would avoid the overflow.

**Not covered by this dataset** (see its tolerance reason): branches
|k| >= 2, the branch cut, and the parts of the plane where a part of W
changes sign (around the branch point -1/e, and for |z| < 3 pi on
branches +-1), where judging each part by its relative error needs a
decision on the conventions. Part 118 (2026-12-25) covers the last of these with
the dataset `lambertw_near`: finding 263.

**Checklist** (findings/README.md):

1. Reproduced in a fresh `cargo new` project with `puruspe = "=0.4.4"`
   (the program and output above).
2. Arbiter: mpmath at 50 and 100 digits agrees at every point (no point
   tagged unstable). Its route is tested against independent ones in
   `reference/tests/test_functions.py`: the defining equation w e^w = z,
   the asymptotic expansion ln z + 2 pi i k - ln(ln z + 2 pi i k) for the
   branch, `mpmath.findroot`, and the first-order and Maclaurin expansions
   for the tiny parts near the axes.
3. Second opinion: SciPy agrees with mpmath at the failing points except
   the near-axis imaginary parts above, where the first-order expansion
   does.
4. Off the grid (seed 20261207, 3,000 random z: k uniform in {-1, 0, 1},
   |z| log-uniform from 1e-20 to the largest double, angle uniform, kept
   where the dataset's region rule holds): 1,540 failures (549, 506 and 485
   on k = -1, 0, 1), every one with |z| >= 4.7e151; no point above 5e151
   passed, and no point below 1.7e151 failed (worst 4.2e-16). 1,535 give
   NaN (all with |z| >= 1.9e152), 5 between 4.7e151 and 1.5e152 return the
   starting guess, 4.9e-5 off.
5. Root cause from the source, above. Severity high by the template's rule of that
   time, medium since part 124
   (silently wrong answers just above the threshold).
