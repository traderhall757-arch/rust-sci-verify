# 263: puruspe lambert_w returns another branch next to the cut, loses digits next to -1/e, and is NaN for tiny z

- **Crate / version:** puruspe 0.4.4, which re-exports the `lambert_w` crate 1.2.34: `puruspe::lambert_w(k, re, im)`, branch k of the complex Lambert W function
- **Severity:** high (silently wrong at ordinary input: `lambert_w(1, 0.5, -1e-8)` is W_0, 0.35 - 5e-9i, instead of W_1, -2.26 + 4.22i)
- **Status:** approved (Claude, checklist complete, 2026-12-25)
- **Affected inputs:** 179 of the 1,910 points of `reference/data/lambertw_near.jsonl` (one complex number, tolerance 1e-13; list `LAMBERT_W_NEAR` in `crates/check-puruspe/src/expected.rs`). Three groups:
  1. **Another branch than asked for** (27 grid points): k = 1 just below the positive real axis, for 0 < x < 0.63 and |y| up to 0.075, returns W_0; for small |z| (below about 1e-7) k = 1 below the real axis and k = -1 above it can land on any branch, or on NaN.
  2. **Next to the branch point -1/e** (108 grid points, k = 0, and k = 1 below and k = -1 above the real axis): digits are lost within about 4e-7 of -1/e, 6.6e-9 of the value at worst.
  3. **Tiny |z| on the branches k = 1 and -1** (44 grid points, |z| = 1e-300 and less): NaN or -inf.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    let w = |k, x, y| println!("W_{k}({x:e} + {y:e}i) = {:?}", puruspe::lambert_w(k, x, y));
    // 1. another branch: these are W_0
    w(1, 0.5, -1e-8);
    w(1, 0.25, -1e-20);
    w(1, 1e-8, -1e-20);
    w(1, 0.5, 1e-8); // the mirror side of the cut: right
    // 2. digits lost next to -1/e
    w(0, -0.36787944117144233, 1e-15);
    w(0, -0.36787944117144233, 1e-10);
    w(-1, -0.36787944117144233, 1e-15);
    // 3. tiny |z|
    w(1, 1e-300, 1e-300);
    w(-1, 1e-170, -1e-170);
}
```

Output:

```text
W_1(5e-1 + -1e-8i) = (0.3517337112491959, -5.204186421068739e-9)
W_1(2.5e-1 + -1e-20i) = (0.20388835470224018, -6.7743276660456844e-21)
W_1(1e-8 + -1e-20i) = (9.999999900000002e-9, -9.999999800000005e-21)
W_1(5e-1 + 1e-8i) = (-2.2591589028846655, 4.220960990564166)
W_0(-3.6787944117144233e-1 + 1e-15i) = (-0.9999999478628556, 5.213714260129663e-8)
W_0(-3.6787944117144233e-1 + 1e-10i) = (-0.9999835127872944, 1.648703148959715e-5)
W_-1(-3.6787944117144233e-1 + 1e-15i) = (-1.0000000521371444, -5.213714631192608e-8)
W_1(1e-300 + 1e-300i) = (NaN, NaN)
W_-1(1e-170 + -1e-170i) = (-inf, NaN)
```

## Expected

| Input (k, re, im) | Crate | mpmath (true value) | SciPy | Group |
|---|---|---|---|---|
| (1, 0.5, -1e-8) | 0.3517337112491959 - 5.204186421068739e-9i | -2.259158894182547 + 4.220960947968228i | -2.2591588941825465 + 4.220960947968228i | 1 |
| (1, 0.25, -1e-20) | 0.20388835470224018 - 6.7743276660456844e-21i | -3.008998009970046 + 4.076529788991597i | the same | 1 |
| (1, 1e-8, -1e-20) | 9.999999900000002e-9 - 9.999999800000005e-21i | -21.500347602046094 + 3.2935991598040135i | the same | 1 |
| (0, -0.36787944117144233, 1e-15) | -0.9999999478628556 + 5.213714260129663e-8i | -0.9999999481858425 + 5.246214289647546e-8i | -0.9999999478628557 + 5.213714251504292e-8i (also wrong) | 2 |
| (-1, -0.36787944117144233, 1e-15) | -1.0000000521371444 - 5.213714631192608e-8i | -1.0000000518141574 - 5.246214652085123e-8i | -1.0000000504658852 - 5.3862697381985664e-8i (also wrong) | 2 |
| (1, 1e-300, 1e-300) | NaN | -696.9757208024578 + 3.9326331820382756i | the same | 3 |
| (-1, 1e-170, -1e-170) | -inf, NaN | -397.077071764331 - 3.936905205128493i | the same | 3 |

Where SciPy is wrong too, the second opinion is the series at the branch point, -1 + p - p^2/3 + 11 p^3/72 - ... with p = sqrt(2 (e z + 1)) (`test_lambertw_near_branch_point_matches_its_series`).

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. The complex function is a new one in puruspe's module `lambert`, with the method of our scirs2-special patch (finding [265](265-scirs2-special-lambert_w.md)). Newton's method for w + ln w = ln z + 2 pi i k (Corless and others 1996) stays on branch k; the argument of w takes the sign of k even where rounding takes w across the cut. W_0 for |z| < 10 comes from Winitzki's approximation (Lect. Notes Comput. Sci. 2667 (2003) 780-789) and Halley's method. Within 0.3 of -1/e, Newton's method finds u = W + 1 from 1 + (u - 1) e^u = e z + 1, with e as the sum of two doubles. Very small and very large z are scaled before the logarithm. All 1,910 points of `lambertw_near` pass (179 failed), worst 8.7e-16 ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13301)`, 1,500 points on the branches -50 to 50, mpmath at 50 digits, tolerance 1e-13): the release is wrong at 281, the fix at none.

What changes for users: about the same time on the principal branch, and 0.40 instead of 0.34 microseconds on the others.

## Notes

- **Root cause of 1** (lambert_w 1.2.34, `src/all_complex_branches.rs`, `determine_start_point`): for |z + 1/e| <= 1 and k = 1 with Im z < 0 (or k = -1 with Im z > 0) the iteration starts from the series at the branch point, -1 - p - p^2/3 - 11 p^3/72. That circle reaches to z = 0.63, far outside the series' use, and Halley's method goes on to a root on another branch. k = -1 has a second start, a Pade approximant for |z - 1/2| <= 1/2, which hides the fault for most of its points; k = 1 has none. **Confirmed** with a copy of the function in double precision (it fails the same 27, 108 and 44 points): with the general start log z + 2 pi i k - log(...) in the two places and the series kept for |z + 1/e| <= 0.3, all 27 points of group 1 are right and nothing else changes.
- **Root cause of 2:** the residual w e^w - z is formed in doubles, but next to -1/e it equals (w + 1)^2 / (2e) minus the distance z + 1/e, so its rounding (about 1e-17) is as large as the distance itself. A method that forms z + 1/e with 1/e held as two doubles and uses the series keeps every digit; xsf 0.8.0 does and passes. The crate's documentation says that the function "may be slightly less accurate close to the branch cut at -1/e, as well as close to zero on branches other than k=0".
- **Root cause of 3:** as in finding 064, the complex division of num-complex squares the modulus of the divisor, here an underflow. Dividing by Smith's method in the copy fixes 30 of the 44; the other 14 have |z| = 5e-324, where e^w is a subnormal number.
- Finding 064 is about |z| above 2e151 in the same function, finding 063 about its real versions.
- Arbiter: mpmath at 50 and at 100 digits rounds to the same double at every point (the generator checks it), and the route is tested against independent ones in `reference/tests/test_functions.py`: the defining equation and the range of each branch at every grid point (Corless et al. 1996), and the series at the branch point.
- Off-grid (scratch scan, not committed, rule 6; Python `random.Random(11802)`, the dataset's route at 50 digits): 5,320 points with |z| up to 3 pi, some spread evenly and the others next to the real axis, next to -1/e and with |z| from 1e-323 to 0.1: 971 fail, 96 of them with an error above 10% and 255 with NaN or an infinity. In a second scan (seed 11805) of k = 1, 0 < x < 1.2 and y from -1e-12 to -0.32, 1,330 of 3,000 are another branch, all with x < 0.632 and |y| < 0.076. SciPy fails 551 of the first 5,320, all but two next to -1/e (at most 5.5e-9); xsf 0.8.0 fails 2 (finding 268).
- Nothing was sent to the crates' authors.
