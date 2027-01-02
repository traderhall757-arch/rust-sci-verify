# 060: puruspe beta subtracts large logarithms, so it is wrong almost everywhere B is a normal number

- **Crate / version:** puruspe 0.4.4 (`puruspe::beta(z, w)`, the complete
  beta function B(a, b) = Gamma(a) Gamma(b) / Gamma(a + b))
- **Severity:** high (silently wrong answers: `beta(1, 1e300)` is 1.0
  instead of 1e-300, `beta(4.5, 1e15)` is 144 times too large,
  `beta(2, 1e15)` is 5.4e-32 instead of 1e-30, `beta(0.5, f64::MAX)` is
  NaN instead of 1.3e-154, `beta(10, 10)` is 3e-11 off)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** 582 of the 666 points of `reference/data/beta.jsonl`
  (tolerance 1e-13): **every** grid point where B(a, b) is a nonzero double.
  The 84 that pass are the 36 overflow points (a = 5e-324, where puruspe
  returns +inf or NaN, as the conventions accept) and 48 where B rounds to
  0 and puruspe also returns 0. Off the grid (checklist step 4) only 1 of
  3,192 random points with a normal B passes. Two exact lists in
  `crates/check-puruspe/src/expected.rs`; the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md):
  - `BETA` (356 points, this finding): beta's own method is the cause.
  - `BETA_LN_GAMMA` (226 points, cited to
    [finding 033](033-puruspe-ln-gamma.md)): the `ln_gamma` errors that
    finding lists are the cause.

  The rule that splits them: replace each of the three `ln_gamma` values
  that finding 033's tolerance (2e-13) calls wrong by the correctly rounded
  logarithm and repeat beta's arithmetic. If the point then passes, it is
  033's; if it still fails, it is this finding's (so a correct `ln_gamma`
  alone would not fix it). Groups of `BETA`, by what puruspe returns:
  1. **NaN at the largest double** (35 points, b = 1.7976931348623157e308,
     every a but 5e-324): ln Gamma(b) is about 1.27e311, beyond the largest
     double, so `ln_gamma(b)` and `ln_gamma(a + b)` are both +inf and their
     difference is NaN. The true B is finite: sqrt(pi / b) = 1.3e-154 at
     a = 1/2, 0 for a >= 1.5 or so.
  2. **1.0** (135 points, b >= 1e20, a from 1e-10 to 1e200): ln Gamma(a) is
     below half an ulp of ln Gamma(b), and ln Gamma(a + b) rounds to the
     same double as ln Gamma(b) (often because a + b rounds to b), so the
     three logarithms cancel to exactly 0 and exp(0) = 1. True values from
     1e10 (B(1e-10, 1e20)) through 1e-300 (B(1, 1e300)) to 0 (78 points,
     e.g. B(1e20, 1e50)).
  3. **+inf** (36 points, a = 1e-300, 1e-100 or 1e-20 with b >= 171.5):
     `ln_gamma(a)` is +inf (finding 033, group 2), but here even the
     correct logarithm (46 to 691) would not save the result, because
     ln Gamma(b) is large enough to swamp it (group 2 or 4). True B is
     about 1/a.
  4. **Other wrong numbers** (150 points, a from 1e-10 to 500, b from 10 to
     1e15): relative errors from 8.0e-13 to 143. exp(la + lb - ls) turns the
     absolute error of the three logarithms into the relative error of B,
     and that absolute error is at least half an ulp of the largest of them:
     2.2e-16 x |ln Gamma| even for correctly rounded logarithms, more with
     `ln_gamma`'s own error within its tolerance. ln Gamma(a + b) reaches
     about 3.3e16 at b = 1e15, where an ulp is 4, so B(2, 1e15) is 95%
     off. Small arguments are affected too: B(10, 10) is 3.0e-11 off;
     with the wrong `ln_gamma(10)` corrected it would still be 4.6e-12 off,
     because `ln_gamma(20)` = 39.3398841871949, within finding 033's
     tolerance (1.2e-13 relative), is 4.6e-12 off in absolute terms, and
     that is the relative error of B.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    // beta's own method (finding 060)
    println!("{:?}", puruspe::beta(1.0, 1e300)); // should be 1e-300
    println!("{:?}", puruspe::beta(1e20, 1e50)); // should be 0.0
    println!("{:?}", puruspe::beta(2.0, 1e15)); // should be 9.99999999999999e-31
    println!("{:?}", puruspe::beta(4.5, 1e15)); // should be 3.6782754857611115e-67
    println!("{:?}", puruspe::beta(0.5, 1e10)); // should be 1.7724538509276716e-5
    println!("{:?}", puruspe::beta(10.0, 10.0)); // should be 1.0825088224469029e-6
    println!("{:?}", puruspe::beta(0.5, f64::MAX)); // should be 1.321956475038127e-154
    println!("{:?}", puruspe::beta(1e-300, 1e300)); // should be 1e300 (rounded: 9.999999999999999e299)
    // ln_gamma's errors (finding 033) showing through
    println!("{:?}", puruspe::beta(1e-300, 1e-300)); // should be 2e300 (rounded: 1.9999999999999998e300)
    println!("{:?}", puruspe::beta(1e-20, 3.0)); // should be 1e20
    println!("{:?}", puruspe::beta(0.5, 0.5)); // should be 3.141592653589793
    println!("{:?}", puruspe::beta(2.5, 7.5)); // should be 0.006854976645863959
}
```

Output (release and debug mode identical): `1.0`, `1.0`,
`5.380186160021138e-32`, `5.301718666092324e-65`, `1.7725234774704852e-5`,
`1.082508822414623e-6`, `NaN`, `inf`, `NaN`, `inf`, `3.1415926535793344`,
`0.006854976645773649`.

## Expected

| Input | Crate | mpmath (true value) | SciPy | Rel. error | List / group |
|---|---|---|---|---|---|
| beta(1, 1e300) | 1.0 | 1e-300 | 1.0000000000000237e-300 | 1e300 | `BETA` 2 |
| beta(1e20, 1e50) | 1.0 | 0.0 | 0.0 | 4.5e307 | `BETA` 2 |
| beta(2, 1e15) | 5.380186160021138e-32 | 9.99999999999999e-31 | 1.0000000000000024e-30 | 0.95 | `BETA` 4 |
| beta(4.5, 1e15) | 5.301718666092324e-65 | 3.6782754857611115e-67 | 3.678275485761195e-67 | 143 | `BETA` 4 |
| beta(0.5, 1e10) | 1.7725234774704852e-5 | 1.7724538509276716e-5 | 1.7724538509276723e-5 | 3.9e-5 | `BETA` 4 |
| beta(10, 10) | 1.082508822414623e-6 | 1.0825088224469029e-6 | 1.0825088224469029e-6 | 3.0e-11 | `BETA` 4 |
| beta(0.5, 1.7976931348623157e308) | NaN | 1.321956475038127e-154 | 1.3219564750381524e-154 | inf | `BETA` 1 |
| beta(1e-300, 1e300) | inf | 9.999999999999999e299 | 9.999999999999763e299 | inf | `BETA` 3 |
| beta(1e-300, 1e-300) | NaN | 1.9999999999999998e300 | 1.9999999999999995e300 | inf | `BETA_LN_GAMMA` |
| beta(1e-20, 3) | inf | 1e20 | 1e20 | inf | `BETA_LN_GAMMA` |
| beta(0.5, 0.5) | 3.1415926535793344 | 3.141592653589793 | 3.1415926535897927 | 3.3e-12 | `BETA_LN_GAMMA` |
| beta(2.5, 7.5) | 0.006854976645773649 | 0.006854976645863959 | 0.00685497664586396 | 1.3e-11 | `BETA_LN_GAMMA` |
| beta(1e-10, 171.5) | 9999999166.690475 | 9999999994.281118 | 9999999994.281763 | 8.3e-8 | `BETA_LN_GAMMA` |

The relative error at beta(1e20, 1e50) is measured against the smallest
normal double, as the harness does for a reference of 0.

Second opinion: SciPy (`scipy.special.beta`) agrees with mpmath within the
tolerance at every row (worst 2.4e-14). On the whole grid it is within
9.9e-14 except at 104 points with b from 171.5 to 1e100 and a at most 500
(up to 2.2e-9 at B(2.5, 1e6)), and it returns NaN at 7 points where B is
0 (ln B < -1e100): (1e100, 1e200), (1e100, 1e300), (1e200, 1e300), and
a = 1e100, 1e200, 1e300 or the largest double with b the largest double.
puruspe fails at all 111 of them too. At the 104 the second route is `mpmath.beta` (a gamma-function product), which is valid
where a + b is exact at the working precision, plus the closed forms B(1, b)
= 1/b and B(m, n) = (m-1)! (n-1)! / (m+n-1)! (tests below).

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `puruspe = "=0.4.4"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits
   to round to the same double. The dataset's route is
   exp(ln Gamma(a) + ln Gamma(b) - ln Gamma(a + b)) evaluated with enough
   extra digits (up to about 330) that neither the cancellation nor the
   rounding of a + b matters, because `mpmath.beta` itself forms a + b at
   the working precision: `mpmath.beta(1e300, 1)` is 1.0 at 50 and at 100
   digits. `reference/tests/test_functions.py` (added with this finding)
   tests the route against B(1, b) = 1/b, B(m, n) with factorials (also at
   b = 1e15 and 1e300), the reflection B(a, 1 - a) = pi / sin(pi a),
   `mpmath.beta` where a + b is exact, the integral at (2.5, 7.5), and the
   asymptotics B(1/2, b) = sqrt(pi / b) at the largest double and
   B(a, b) = 1/a at a = 1e-300, b = 1e300; and it pins the `mpmath.beta`
   failure above.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 4,000 random pairs (Python `random.Random(20261203)`,
   6 significant digits, a <= b): 40% with a, b = 10^u, u uniform in
   [-3, 3]; 30% with u in [-300, 300]; 20% with a uniform in (0, 200) and
   b = 10^u, u in [0, 20]; 10% with a = 10^u, u in [-300, -16], and
   b = 10^u, u in [-3, 6]. Reference: the dataset's route at 50 and 100
   digits (both round to the same double at every point). puruspe values
   from the release build of the reproduction project (no panics).
   - B normal (3,192 points): 3,191 fail; the one that passes is
     B(0.901305, 0.98716), 7.1e-14 off.
   - B subnormal (11): 7 pass (the error is relative to the smallest normal
     double there), 4 fail.
   - B rounds to 0 (797): 449 pass, 348 fail (346 return 1.0, group 2).
   - By the rule above: 1,784 are this finding's (648 wrong numbers,
     711 +inf, 392 1.0, 33 NaN where both a and b are tiny and every
     `ln_gamma` is +inf), and 1,759 finding 033's (1,221 wrong numbers up to
     1.8e-8 off, 308 +inf, 230 NaN), all with a at most 68.8 and b at most
     7,263, where the logarithms are small enough that correcting
     `ln_gamma` suffices.
5. **Root cause** (from the source, `src/beta.rs` lines 33 to 36):
   `beta` is `(ln_gamma(z) + ln_gamma(w) - ln_gamma(z + w)).exp()` after
   an assert that both arguments are positive. The rule at the top
   classifies every failing grid and random point by recomputing that
   expression with corrected logarithms (Python, matching the crate's
   values bit for bit before the correction). Leads for a fix, not tried
   here: Boost's `beta` (a ratio of Lanczos sums with the power terms
   combined, no difference of large logarithms; Boost Software License)
   and, for a large and b small, the `algdiv` and `betaln` routines of
   DiDonato and Morris (ACM TOMS 708, 1992), which compute
   ln(Gamma(b) / Gamma(a + b)) without forming either logarithm; for
   B beyond the range of ln Gamma (group 1), the same ratio, which stays
   finite. The returned value would still need `ln_gamma`'s own fixes
   (finding 033) wherever it is used.

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. With c = a + b, B(a, b) = (a / c)^a (b / c)^b R(c) / (R(a) R(b)), where R(z) = z^z e^-z / Gamma(z) is the first patch's `rgamma_scaled`, so that no large numbers are subtracted. The rounding error of a / c, which the power magnifies, is put back. The same method is in the statrs patch (finding [139](139-statrs-beta.md)). All points of `beta` pass (582 failed), worst 2.1e-15 ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13301)`, 573 points with a normal B, mpmath, tolerance 1e-13): the release is wrong at 523, the fix at none.

What changes for users: 169 instead of 62 nanoseconds.

## Notes

- puruspe documents a panic for z <= 0 or w <= 0, so the grid has only
  positive arguments; SciPy also defines B for negative non-integers, but
  that is outside puruspe's contract.
- `betai` (finding 001) and `invbetai` (finding 057) do not call `beta`;
  they build their own prefactor from `ln_gamma` and are not affected by
  this finding beyond what those findings already say.
