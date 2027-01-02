# 059: puruspe inverf rounds 1 - p, so it is wrong for small |p| and near p = -1, and inherits inverfc's errors

- **Crate / version:** puruspe 0.4.4 (`puruspe::inverf(p)`, the inverse
  error function: the x with erf(x) = p)
- **Severity:** high (silently wrong answers: `inverf(1e-20)` is
  -2.02e-16 instead of 8.86e-21 (wrong sign, 4 orders too large),
  `inverf(0)` is -2.02e-16 instead of 0, `inverf(-0.9999999999999999)` is
  -100 instead of -5.86, `inverf(1)` is 100 instead of +inf)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** 109 of the 263 points of
  `reference/data/erfinv.jsonl` (tolerance 1e-13): every grid point with
  0 <= |p| <= 1e-4, p = -1e-3, the poles p = +-1, and 9 of the 16 points
  p = -(1 - 10^-k). Off-grid: every |p| up to about 4.6e-4 (and some up to
  about 1e-3 for p < 0), and p within about 6e-5 of -1 (some pass there,
  depending on how 1 - p rounds). Positive p near 1 and everything in
  between passes. The exact lists are `INVERF` (104 points, groups 1 and
  2) and `INVERF_INVERFC` (5 points, group 3) in
  `crates/check-puruspe/src/expected.rs`; the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md).
  Three groups, by cause (checklist step 5). A point is in groups 1 or 2
  when the exact inverse of the rounded q = fl(1 - p) is already outside
  the tolerance (so even a perfect `inverfc` could not pass it), and in
  group 3 otherwise:
  1. **1 - p rounded, small |p|** (95 points: 0 < |p| <= 1e-4 and
     p = -1e-3, except +-5e-324): `inverf(p)` is `inverfc(1.0 - p)`. The
     double q = 1 - p keeps p only to an absolute 2^-54 (about 5.6e-17,
     for p > 0) or 2^-53 (about 1.1e-16, for p < 0, where q is in [1, 2)),
     so p, and with it the answer (about 0.886 p), gets a relative error
     of about 1e-16 / |p|: 3.1e-11 at p = -1e-5, 2.3e-6 at 1e-10. Below
     |p| of about 5.6e-17 (p > 0) or 1.1e-16 (p < 0), q is exactly 1 and
     the answer does not depend on p at all: `inverfc(1)` is -2.02e-16
     (finding 058, group 3), so every tiny p, positive or negative, gives
     the same negative number. The residual near erfc = 1 inside
     `inverfc` (finding 058, group 3) adds an error of the same size
     (`inverf(1e-16)` = -9.30e-17, wrong sign, where the exact inverse of
     q = 1 - 2^-53 is 9.84e-17). erfinv is well conditioned near 0
     (|p erfinv'(p) / erfinv(p)| -> 1), so the loss is the method's alone.
  2. **1 - p rounded, p near -1** (9 points: p = -(1 - 10^-k) for
     k = 5..9, 12, 13, 15, 16): for p < 0, q = 1 - p is in (1, 2), where
     doubles are 2^-52 apart, so q is rounded; `inverfc` then works with
     2 - q = 1 + p (exact by Sterbenz's lemma, but of the rounded q), which
     carries an absolute error of up to 2^-53 against a true 1 + p that is
     itself tiny. Relative errors 5.4e-13 (p = -0.99999) to 1.8e-3
     (p = -0.999999999999999); at p = -(1 - 2^-53) = -0.9999999999999999,
     q rounds to exactly 2 and `inverfc(2)` returns -100 (finding 058,
     group 2): -100 instead of -5.86. For p > 0 near 1, q = 1 - p is exact
     (Sterbenz's lemma), so the upper tail passes; the two tails of an odd
     function behave differently.
  3. **inverfc's own errors** (5 points): at the poles p = 1 and p = -1,
     q = 0 and q = 2 and `inverfc` returns 100 and -100 (finding 058,
     group 2; the true values are +inf and -inf, and under rule 4 of
     `CLAUDE.md` a finite value at a pole is wrong). At p = 0 and
     p = +-5e-324, q is exactly 1, whose exact inverse (0) is within the
     tolerance, but `inverfc(1)` = -2.02e-16 (finding 058, group 3).
     Off the grid the same residual also decides a few points with
     |p| around 1e-4 where fl(1 - p) happens to be accurate enough.
     `inverfc`'s subnormal tail (finding 058, group 4) cannot be reached:
     q = 1 - p is at least 2^-53.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    println!("{:?}", puruspe::inverf(0.0)); // should be 0.0
    println!("{:?}", puruspe::inverf(1e-20)); // should be 8.86226925452758e-21
    println!("{:?}", puruspe::inverf(1e-16)); // should be 8.86226925452758e-17
    println!("{:?}", puruspe::inverf(1e-10)); // should be 8.862269254527581e-11
    println!("{:?}", puruspe::inverf(-1e-5)); // should be -8.862269254759594e-6
    println!("{:?}", puruspe::inverf(-0.999999999999)); // should be -5.042031898572696
    println!("{:?}", puruspe::inverf(-0.9999999999999999)); // should be -5.8635847487551676
    println!("{:?}", puruspe::inverf(1.0)); // should be inf
    println!("{:?}", puruspe::inverf(-1.0)); // should be -inf
    println!("{:?}", puruspe::inverf(0.9999999999999999)); // 5.8635847487551676 (passes)
}
```

Output (release and debug mode identical): `-2.0213890714808162e-16`,
`-2.0213890714808162e-16`, `-9.303398428749815e-17`,
`8.862248898930394e-11`, `-8.862269255035073e-6`, `-5.042021094113473`,
`-100.0`, `100.0`, `-100.0`, `5.863584748755168`.

## Expected

| Input | Crate | mpmath (true value) | SciPy | Rel. error | Group |
|---|---|---|---|---|---|
| inverf(1e-20) | -2.0213890714808162e-16 | 8.86226925452758e-21 | 8.86226925452758e-21 | 2.3e4 | 1 |
| inverf(1e-16) | -9.303398428749815e-17 | 8.86226925452758e-17 | 8.86226925452758e-17 | 2 | 1 |
| inverf(1e-10) | 8.862248898930394e-11 | 8.862269254527581e-11 | 8.862269254527581e-11 | 2.3e-6 | 1 |
| inverf(-1e-5) | -8.862269255035073e-6 | -8.862269254759594e-6 | -8.862269254759592e-6 | 3.1e-11 | 1 |
| inverf(-0.999999999999) | -5.042021094113473 | -5.042031898572696 | -5.042031898572696 | 2.1e-6 | 2 |
| inverf(-0.9999999999999999) | -100.0 | -5.8635847487551676 | -5.8635847487551676 | 16 | 2 |
| inverf(1) | 100.0 | +inf (pole) | inf | - | 3 |
| inverf(-1) | -100.0 | -inf (pole) | -inf | - | 3 |
| inverf(0) | -2.0213890714808162e-16 | 0 | 0.0 | 9.1e291 | 3 |

-0.9999999999999999 is -(1 - 2^-53). The relative error at inverf(0) is
measured against the smallest normal double, as the harness does for a
reference of 0.

Second opinion: SciPy (`scipy.special.erfinv`) agrees with mpmath within
the tolerance at all 107 failing finite grid points (its worst error on the
whole grid is 2.2e-16), and returns the infinities at the poles.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `puruspe = "=0.4.4"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits
   to round to the same double. `erfinv` is `mpmath.erfinv` (a root finder
   on `mpmath.erf`), tested against the normal quantile route
   -Phi^-1((1 - p) / 2) / sqrt 2 (Newton's method on log Phi, a different
   algorithm), its odd symmetry and the Maclaurin series at tiny p
   (`reference/tests/test_functions.py`, added with this finding).
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random points (Python `random.Random(20261202)`):
   p = +-10^u with u uniform in [-323.3, 0] (1,000), p = +-(1 - 10^-u)
   with u uniform in [0, 15.6] (1,000), and p uniform in (-1, 1) (1,000),
   random signs. Reference `mpmath.erfinv` at 50 and 100 digits (both
   rounding to the same double). 1,181 fail, all in these groups: 992 with
   |p| from 5e-324 to 4.6e-4 (every random point in that range fails):
   974 in group 1 and 18 in group 3 (15 subnormal points with |p| up to
   1.3e-321, where q is exactly 1 and 0 is within the tolerance of the true
   value, and 3 points with |p| from 1.6e-4 to 4.6e-4, where fl(1 - p)
   happens to be close enough but `inverfc`'s residual near erfc = 1 is
   not); and 189 with p from -0.99994 to -(1 - 3 2^-53), group 2 (165
   points in that range pass, depending on how 1 - p rounds). No point
   with 4.6e-4 < |p| < 0.99994 fails, no positive p near 1 fails, and the
   uniform sample has no failure. No panic: q is never below 2^-53, where
   finding 058's panic lives.
5. **Root cause** (from the source, `src/error.rs` lines 105 to 107,
   `inverfc(1f64 - p)`, a port of Numerical Recipes' `inverf`; the crate's
   README cites Press et al., *Numerical Recipes*, 2007), confirmed with a
   copy (scratch, not committed): one that returns +-inf at p = +-1,
   computes sign(p) inverfc(1 - |p|) for |p| >= 1/2 (1 - |p| exact, q in
   [2^-53, 1/2], where puruspe's own `inverfc` is accurate), and for
   |p| < 1/2 solves erf(x) = p by Newton's method with the Maclaurin series
   of erf (DLMF 7.6.1) from the start sqrt(pi)/2 (p + pi p^3 / 12)
   (DLMF 7.17.3) passes every grid point and all 3,000 random points.
   Every random point that fails is classified by the exact inverse of
   the rounded q = fl(1 - p) (mpmath at 60 digits): above the tolerance
   means groups 1 or 2, within it group 3.

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. For |p| < 1/2, `inverf` starts from the first terms of its Maclaurin series (DLMF 7.17.3) and takes two of Halley's steps on `erf`; otherwise it is `inverfc(1 - |p|)`, which is exact there, with the sign of p. All points of `erfinv` pass (109 failed), worst 3.5e-16 ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13301)`, 1,500 points, mpmath, tolerance 1e-13): the release is wrong at 594, the fix at none.

What changes for users: 156 instead of 252 nanoseconds.

## Notes

- `inverf(p)` is a one-line wrapper, `inverfc(1.0 - p)`; finding 058's
  notes predicted that it inherits `inverfc`'s errors and adds the
  rounding of 1 - p. This finding counts both, by the rule at the top.
- Groups 1 and 2 are not `inverfc` bugs: `inverfc` gets an exact double
  q and is accurate for q in [2^-53, 1/2] (it passes every such point on
  `norm_ppf`, finding 058). The input it is given is already wrong.
