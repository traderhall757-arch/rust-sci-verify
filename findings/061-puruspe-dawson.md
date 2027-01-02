# 061: puruspe dawson pairs each coefficient with the wrong term, so it is wrong for almost every |x| >= 0.2

- **Crate / version:** puruspe 0.4.4 (`puruspe::dawson(x)`, Dawson's
  integral F(x) = exp(-x^2) * integral from 0 to x of exp(t^2) dt)
- **Severity:** high (silently wrong answers, often with the wrong sign:
  `dawson(0.5)` is -1.0 instead of 0.424, `dawson(2)` is 0.857 instead of
  0.301; plus a panic in debug builds and NaN in release builds for
  |x| >= about 7.38e18)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** 256 of the 357 points of
  `reference/data/dawson.jsonl` (tolerance 1e-13). The 101 that pass are
  x = 0 and the points with 0 < |x| < 0.0625 (10^-k, decades down to
  1e-300 and the subnormals). Off the grid (checklist step 4) every random
  |x| from 0.2 to 7.38e18 fails. One exact list, `DAWSON`, in
  `crates/check-puruspe/src/expected.rs`; the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md). Groups, by
  cause (the code is in "Root cause" below):
  1. **Wrong answers for 0.2 <= |x| <= 1e4** (186 grid points: every
     grid |x| from 0.25 to 15): the loop pairs the coefficient
     exp(-((2i+1)h)^2) with the term for 2i+3 instead of 2i+1. Relative
     errors from 0.66% to 398%; 22 grid points (`dawson(0.5)`,
     `dawson(1)`, ...) have the wrong sign. With that fixed, group 2's
     cause still leaves every one of them up to 3.8e-7 off.
  2. **Step h = 0.4** (2 grid points, x = +-1e10, 4.0e-7 off): Rybicki's
     method with h = 0.4 and 6 terms (Numerical Recipes' choice, which
     puruspe's doc comment repeats as "accurate to about 2e-7") cannot reach
     double precision anywhere in its range. At +-1e10 the shifted pairing
     of group 1 happens not to matter (x - n0 h rounds to 0, so every
     exponential is 1), so only this cause shows.
  3. **Maclaurin series cut after x^7 for |x| < 0.2** (8 grid points,
     |x| = 0.0625, 0.1, 0.125 and 0.1875): the omitted term
     16 x^9 / 945 makes the relative error about 0.017 x^8: 3.9e-12 at
     0.0625, 2.6e-8 at 0.1875 (4.3e-8 at 0.2).
  4. **Integer overflow for |x| >= about 7.38e18** (60 grid points: every
     decade from 1e20 and the largest double, both signs):
     `2 * (0.5 * xx / h + 0.5) as u64` overflows once the cast is at least
     2^63. Debug builds (the harness runs them) panic with "attempt to
     multiply with overflow" (`src/dawson.rs:33`); release builds wrap and
     return NaN. The true value is close to 1/(2x).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    // group 1: each coefficient paired with the wrong term
    println!("{:?}", puruspe::dawson(0.25)); // should be 0.23983916356289822
    println!("{:?}", puruspe::dawson(0.5)); // should be 0.4244363835020223
    println!("{:?}", puruspe::dawson(-0.5)); // should be -0.4244363835020223
    println!("{:?}", puruspe::dawson(1.0)); // should be 0.5380795069127684
    println!("{:?}", puruspe::dawson(2.0)); // should be 0.30134038892379195
    println!("{:?}", puruspe::dawson(15.0)); // should be 0.033407906808639226
    // group 2: step h = 0.4
    println!("{:?}", puruspe::dawson(1e10)); // should be 5e-11
    // group 3: Maclaurin series cut after x^7
    println!("{:?}", puruspe::dawson(0.1875)); // should be 0.1831666509246007
    println!("{:?}", puruspe::dawson(0.0625)); // should be 0.06233749361289894
    // group 4: integer overflow (debug: panic; release: NaN)
    println!("{:?}", puruspe::dawson(1e20)); // should be 5e-21
}
```

Output (release): `0.2561417935058726`, `-1.0000618396179175`,
`1.0000618396179175`, `-0.1121238344615995`, `0.8565952256628112`,
`0.03938934380045374`, `4.9999979925950155e-11`, `0.18316664610590255`,
`0.062337493612652735`, `NaN`. Debug mode prints the same first nine
values, then panics at `src/dawson.rs:33:14` with "attempt to multiply
with overflow".

## Expected

| Input | Crate | mpmath (true value) | SciPy | Rel. error | Group |
|---|---|---|---|---|---|
| dawson(0.25) | 0.2561417935058726 | 0.23983916356289822 | 0.23983916356289822 | 6.8e-2 | 1 |
| dawson(0.5) | -1.0000618396179175 | 0.4244363835020223 | 0.4244363835020223 | 3.4 | 1 |
| dawson(-0.5) | 1.0000618396179175 | -0.4244363835020223 | -0.4244363835020223 | 3.4 | 1 |
| dawson(1) | -0.1121238344615995 | 0.5380795069127684 | 0.5380795069127684 | 1.2 | 1 |
| dawson(2) | 0.8565952256628112 | 0.30134038892379195 | 0.301340388923792 | 1.8 | 1 |
| dawson(15) | 0.03938934380045374 | 0.033407906808639226 | 0.033407906808639226 | 0.18 | 1 |
| dawson(1e10) | 4.9999979925950155e-11 | 5e-11 | 5e-11 | 4.0e-7 | 2 |
| dawson(0.1875) | 0.18316664610590255 | 0.1831666509246007 | 0.18316665092460063 | 2.6e-8 | 3 |
| dawson(0.0625) | 0.062337493612652735 | 0.06233749361289894 | 0.062337493612898864 | 3.9e-12 | 3 |
| dawson(1e20) | panic (debug), NaN (release) | 5e-21 | 5e-21 | | 4 |

Second opinion: SciPy (`scipy.special.dawsn`, the Faddeeva package) agrees
with mpmath within the tolerance at every row and at every grid point
(worst 1.3e-15, at x = +-0.0625).

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `puruspe = "=0.4.4"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits
   to round to the same double. The dataset's route is
   sqrt(pi)/2 exp(-x^2) erfi(x). `reference/tests/test_functions.py`
   (added with this finding) tests it against a different mpmath algorithm,
   x M(1, 3/2, -x^2) (Kummer's function), at nine points from 1e-20 to 1e3
   with odd symmetry; against the differential equation F' = 1 - 2x F; the
   Maclaurin series at 5e-324, 2^-1022 and 1e-150; and the asymptotic
   series 1/(2x) (1 + 1/(2x^2) + 3/(4x^4) + 15/(8x^6)) at 1e3, 1e20, 1e300
   and the largest double.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random x (Python `random.Random(20261204)`): 1,000
   uniform in [-16, 16], 1,000 with |x| = 10^u, u uniform in [-20, 3], and
   1,000 with u uniform in [3, 308.25], each with a random sign. Reference:
   the dataset's route at 50 digits. puruspe values from a debug build
   (as the harness runs it), panics caught. 2,187 fail:
   - all 1,156 with 0.2 <= |x| <= 1e4 (group 1; errors from 6.2e-5 to
     442%, 1,134 above 1%, 60 with the wrong sign);
   - all 44 with 1e4 < |x| < 7.38e18 (groups 1 and 2; up to 82%);
   - all 952 with |x| >= 7.38e18 panic (group 4; the smallest such |x| was
     1.1e19, the largest below the boundary 3.1e18, which did not panic);
   - 35 of the 848 with |x| < 0.2 (group 3; the smallest failing |x| is
     0.040, the worst error 4.4e-8).

   A switchable copy of `dawson` (bit-identical to puruspe at all 3,000
   random and 357 grid points with every switch off) confirms each cause.
   With four remedies it passes every grid and random point: the loop
   advancing after each term (as in Numerical Recipes' own code); h = 0.2
   with 16 terms; the Maclaurin series summed until the terms are below
   1e-18 relative; and, for |x| > 1e4, the asymptotic series above (which
   also avoids the overflow). Leaving out one remedy at a time: without
   the loop fix 1,156 random and 186 grid points fail (up to 513%);
   without the smaller step 1,156 and 186 (up to 4.0e-7); without the
   series 35 and 8; without the large-x branch 952 and 60 (the panics).
5. **Root cause** (from the source, `src/dawson.rs` lines 28 to 52):
   - Group 1: puruspe's loop runs `d1 += 2.; d2 -= 2.; e1 *= e2;` before
     `sum += cval * (e1 / d1 + 1.0 / (d2 * e1))`. In Numerical Recipes
     the increments come after each term (`for (i=1;i<=NMAX;i++,d1+=2.0,
     d2-=2.0,e1*=e2)`), so coefficient i multiplies
     exp(2 x' h (2i+1)) / (n0 + 2i+1) and its mirror; puruspe uses 2i+3,
     and the first pair of terms (the largest) is never added.
   - Group 2: Rybicki's formula with step h has a relative error of about
     exp(-(pi / (2h))^2), 2e-7 at h = 0.4, plus the 6-term cut-off.
   - Group 3: `x * (1.0 - a1 * x2 * (1.0 - a2 * x2 * (1.0 - a3 * x2)))`
     is the series up to x^7 only.
   - Group 4: `n0 = 2 * (0.5 * xx / h + 0.5) as u64`: the cast saturates
     at u64::MAX and doubling overflows from 2^63, about x = 7.38e18.

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. Rybicki's sum now pairs each weight with its own term, with the step 1/4 in place of 0.4, which leaves 7e-18 (Computers in Physics 3 (1989) 85-87). Below 1/2 the Maclaurin series (DLMF 7.6.3) and from 7 on the asymptotic series (DLMF 7.12.1) take its place, so there is no overflow for a huge x. All points of `dawson` pass (256 failed), worst 4.9e-16, and with it the 254 points of `faddeeva` that failed for this reason ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13301)`, 1,500 points, mpmath, tolerance 1e-13): the release is wrong at 1,255, the fix at none.

What changes for users: 10 instead of 25 nanoseconds below 1/2, 46 instead of 41 up to 7, 19 instead of 41 above.

## Notes

- puruspe's doc comment says "Accurate to about 2e-7 for small inputs";
  even that is not met for most inputs because of group 1.
- Dawson's integral is odd and well conditioned
  (|x F'(x) / F(x)| <= 1.37), so the dataset uses the usual 1e-13; the
  reason is in `reference/data/dawson.jsonl`.
- Part 118 (2026-12-25): the same error reaches `puruspe::faddeeva` below the
  real axis, at 318 points of `faddeeva_lower` (list `FADDEEVA_LOWER_DAWSON`,
  finding 062, "Notes").
