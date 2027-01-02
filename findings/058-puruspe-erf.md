# 058: puruspe erf is 0 or inaccurate for small |x|; inverfc is finite at its poles, inaccurate near erfc = 1 and in the subnormal tail, and panics at 5e-324

- **Crate / version:** puruspe 0.4.4 (`puruspe::erf(x)`, the error
  function, and `puruspe::inverfc(q)`, the x with erfc(x) = q: the inverse
  complementary error function; `puruspe::erfc` passes, see Notes)
- **Severity:** high (silently wrong answers: `erf(1e-20)` is 0 instead of
  1.13e-20, `inverfc(0)` is 100 instead of +inf, `inverfc(1 - 2e-15)` is
  13% off; a panic "erfccheb requires nonnegative argument" for
  `inverfc(5e-324)`)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** `erf`: 94 of the 211 points of
  `reference/data/erf.jsonl` (tolerance 1e-13), every point with
  5e-324 < |x| <= 1e-4 (off-grid: every |x| from about 4e-321 to 8.6e-4).
  `inverfc`: 10 of the 138 points of `reference/data/norm_ppf.jsonl`
  (tolerance 1e-13), checked as Phi^-1(p) = -sqrt(2) inverfc(2p) (see
  Notes); off-grid: q = 0 and 2, q within about 3e-3 of 1, and q below
  about 1e-314. The exact lists are `ERF` (94 points) and `INVERFC`
  (10 points) in `crates/check-puruspe/src/expected.rs`; the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md).
  Four groups, by cause (checklist step 5):
  1. **erf as 1 - erfc** (`erf`, 94 points): `erf(x)` is computed as
     `1.0 - erfccheb(x)` (and `erfccheb(-x) - 1` for x < 0). For small
     |x|, erfc(x) is about 1 - 1.128 x, close to 1, so the subtraction
     cancels and keeps erfc's absolute rounding error of about 1e-16: the
     relative error is about 1e-16 / |x|
     (1.1e-11 at x = 1e-5, 3.9e-7 at 1e-10, 11% at 1e-15), and for
     |x| below about 1e-16 erfc rounds to exactly 1 and erf returns 0
     (relative error 1, for every |x| down to the smallest doubles).
     erf is well conditioned there (|x erf'(x) / erf(x)| <= 1), so the
     loss is the method's alone.
  2. **Finite values at the poles** (`inverfc`, 2 points: p = 0 and
     p = 1, i.e. q = 0 and q = 2): the code returns 100 for q <= 0 and
     -100 for q >= 2 ("Return arbitrary large pos or neg value"); the true
     values are +inf and -inf. Under rule 4 of `CLAUDE.md` a finite value
     at a pole is wrong.
  3. **The residual near erfc = 1** (`inverfc`, 7 points: p = 1/2 and
     1/2 +- 10^-k for k = 5, 10, 15, i.e. q within 2e-5 of 1): the two
     Halley steps use the residual `erfc(x) - pp`. Near q = 1 the root x
     is small, erfc(x) is a double close to 1 with an absolute error of
     about 1e-16, and so x is known only to about 1e-16 absolute: relative
     errors 4.3e-12 (q = 1 - 2e-5) to 13% (q = 1 - 2e-15), and
     `inverfc(1)` = -2.02e-16 instead of 0. The quantile is ill-conditioned
     in q there, but q is an exact double and 1 - q is exact for
     q >= 1/2 (Sterbenz's lemma), so an accurate method (solve
     erf(x) = 1 - q with an accurate erf) reaches a few ulps.
  4. **The subnormal tail** (`inverfc`, 1 point: p = 5e-324, i.e.
     q = 1e-323; off-grid every q below about 1e-314 can fail, and
     q = 5e-324 panics): near the root erfc(x) and exp(-x^2) are
     subnormals with few significant bits (at q = 1e-323 the doubles are
     4.9e-324 apart, so the residual is known to about 50%), and the
     Halley step cannot resolve x: `inverfc(1e-323)` = 27.199385, true
     27.200563 (4.3e-5). At q = 5e-324, q / 2 underflows to 0, the start
     t = sqrt(-2 ln(q / 2)) is +inf, the rational guess is inf / inf =
     NaN, and `erfc(NaN)` takes its `x >= 0` test as false and calls
     `erfccheb(-NaN)`, whose `assert!(z >= 0)` panics.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    println!("{:?}", puruspe::erf(1e-20)); // should be 1.1283791670955125e-20
    println!("{:?}", puruspe::erf(1e-15)); // should be 1.1283791670955127e-15
    println!("{:?}", puruspe::erf(1e-10)); // should be 1.1283791670955126e-10
    println!("{:?}", puruspe::erf(1e-5)); // should be 1.1283791670579e-5
    println!("{:?}", puruspe::inverfc(0.0)); // should be inf
    println!("{:?}", puruspe::inverfc(2.0)); // should be -inf
    println!("{:?}", puruspe::inverfc(1.0)); // should be 0.0
    println!("{:?}", puruspe::inverfc(0.999999999999998)); // should be 1.7710371678247454e-15
    println!("{:?}", puruspe::inverfc(1e-323)); // should be 27.200563366536258
    let r = std::panic::catch_unwind(|| puruspe::inverfc(5e-324)); // should be 27.21329321081295
    println!("{r:?}");
}
```

Output (release and debug mode identical): `0.0`,
`9.992007221626409e-16`, `1.1283796119698764e-10`,
`1.1283791670702037e-5`, `100.0`, `-100.0`, `-2.0213890714808162e-16`,
`1.5356765119453996e-15`, `27.19938510526108`, then the panic message
"erfccheb requires nonnegative argument" and `Err(Any { .. })`.

## Expected

| Input | Crate | mpmath (true value) | SciPy | Rel. error | Group |
|---|---|---|---|---|---|
| erf(1e-20) | 0.0 | 1.1283791670955125e-20 | 1.1283791670955125e-20 | 1 | 1 |
| erf(1e-15) | 9.992007221626409e-16 | 1.1283791670955127e-15 | 1.1283791670955127e-15 | 0.11 | 1 |
| erf(1e-10) | 1.1283796119698764e-10 | 1.1283791670955126e-10 | 1.1283791670955126e-10 | 3.9e-7 | 1 |
| erf(1e-5) | 1.1283791670702037e-5 | 1.1283791670579e-5 | 1.1283791670579e-5 | 1.1e-11 | 1 |
| inverfc(0) | 100.0 | +inf (pole) | inf | - | 2 |
| inverfc(2) | -100.0 | -inf (pole) | -inf | - | 2 |
| inverfc(1) | -2.0213890714808162e-16 | 0 | -0.0 | 9.1e291 | 3 |
| inverfc(1 - 2e-15) | 1.5356765119453996e-15 | 1.7710371678247454e-15 | 1.7710371678247458e-15 | 0.13 | 3 |
| inverfc(1e-323) | 27.19938510526108 | 27.200563366536258 | 27.200563366536258 | 4.3e-5 | 4 |
| inverfc(5e-324) | panic | 27.21329321081295 | inf | - | 4 |

1 - 2e-15 is the double 0.999999999999998. The relative error at
inverfc(1) is measured against the smallest normal double, as the harness
does for a reference of 0. The inverfc rows are the dataset's points
written for inverfc itself (q = 2p, true value -Phi^-1(p) / sqrt 2); the
last row is off-grid.

Second opinion: SciPy (`scipy.special.erf` on `erf`,
`scipy.stats.norm.ppf` on `norm_ppf`) agrees with mpmath within the
tolerance at all 104 failing grid points (the dataset reports no SciPy
failure on either grid); for the poles SciPy returns the infinities. Off
the grid SciPy's `erfcinv(5e-324)` is inf, so that row was checked by a
second route instead: `mpmath.erfinv(1 - q)` at 400 digits (1 - q exact)
gives 27.21329321081295, and 27.200563366536258 at q = 1e-323.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `puruspe = "=0.4.4"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits
   to round to the same double. `erf` is `mpmath.erf`, tested against the
   lower incomplete gamma function gamma(1/2, x^2) / sqrt(pi), its odd
   symmetry and the Maclaurin series at tiny x
   (`reference/tests/test_functions.py`, added with this finding).
   `norm_ppf` is Newton's method on log Phi, tested there against the
   normal cdf and against `mpmath.erfinv` since the dataset was added
   (Milestone 4, with statrs `Normal`).
3. **Second opinion**: see "Expected".
4. **Off-grid**: 6,000 random points (Python `random.Random(20261201)`),
   reference by `mpmath.erf` and, for inverfc, -Phi^-1(q / 2) / sqrt 2 by
   the dataset's route, each at 50 and 100 digits (both rounding to the
   same double):
   - `erf`: 3,000 points, half with |x| = 10^u, u uniform in
     [-323.3, 0.78], half with x uniform in [-6, 6], random sign.
     1,465 fail, all in group 1: every point with |x| from 3.9e-321 to
     8.6e-4 fails and no other point does (below about 2e-321 the metric
     measures errors relative to the smallest normal double, so erf's 0
     there counts as within tolerance).
   - `inverfc`: 3,000 points: q = 10^u with u uniform in [-323.3, 0]
     (1,000), q = 1 +- 10^-u with u uniform in [0, 15.6] (1,000), and q
     uniform in (0, 2) (1,000). 845 fail, all in groups 3 and 4: 816 in
     group 3 (|q - 1| from 2.2e-16 to 3.0e-3, up to 88% relative; between
     1.3e-5 and 3.0e-3 some points pass) and 29 in group 4 (q from 5e-324
     to 8.7e-315, up to 5.8e-5 relative where finite; between 3.6e-315 and
     8.7e-315 some points pass), 2 of them panics at q = 5e-324. No other
     point fails.
5. **Root cause** (from the source, `src/error.rs`, a port of Numerical
   Recipes' `erfccheb`, `erf` and `inverfc`; the crate's README cites
   Press et al., *Numerical Recipes*, 2007), confirmed with copies
   (scratch, not committed):
   - group 1: `erf` (lines 27 to 33) as above; a copy that sums the
     Maclaurin series (DLMF 7.6.1) for |x| < 1/2 and keeps
     `1 - erfccheb(x)` above passes every grid point and all 3,000 random
     points (worst 4.3e-16).
   - groups 2 to 4: `inverfc` (lines 69 to 90) as above. A copy that
     returns +-inf at q = 0 and 2; solves erf(x) = 1 - pp with that
     accurate erf by Newton's method for pp > 1/2 (group 3); solves
     ln erfc(x) = ln q with ln erfc(x) = ln erfcx(x) - x^2, x^2 split
     exactly by `mul_add`, and the start sqrt(-ln q), for q < 1e-300
     (group 4); and keeps puruspe's own two Halley steps elsewhere,
     passes every grid point and all 3,000 random points (worst
     5.9e-16). `puruspe::erfcx` used there passes its own dataset with a
     worst error of 2.2e-16.

## Fix

Part 133 (2027-01-02), in [the second puruspe patch](../fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch), held, not submitted (rule 8), copied in `crates/puruspe-fix`. For |x| < 1/2, `erf` is its Maclaurin series (DLMF 7.6.1). `inverfc(p)` is `inverf(1 - p)` between 1/2 and 1, where 1 - p is exact, minus `inverfc(2 - p)` above 1, and Newton's method on ln erfc(x) = ln erfcx(x) - x^2 below 1e-292; at 0 and 2 it is infinite. All points of `erf` and `norm_ppf` pass (94 and 10 failed), worst 4.6e-16 ([reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)).

Off the grid (scratch scan, not committed; Python `random.Random(13301)`, mpmath, tolerance 1e-13): 1,500 points for each function. The release is wrong at 722 for `erf` and 268 for `inverfc`, the fix at none.

What changes for users: `erf` takes 8 instead of 64 nanoseconds below 1/2 and as long as before above, `inverfc` 158 instead of 250.

## Notes

- `inverfc` is checked on the normal quantile data through
  Phi^-1(p) = -sqrt(2) erfc^-1(2p) (DLMF 7.17.2 with
  Phi(x) = erfc(-x / sqrt 2) / 2, DLMF 7.18): puruspe has no normal
  quantile, and this is how its users get one. 2p is exact, so `inverfc`
  sees an exact input; the product with the rounded sqrt(2) adds at most
  about 2.2e-16. There is no separate erfcinv dataset; the off-grid scan
  above checks `inverfc` itself, including 1 < q < 2.
- `puruspe::erfc` passes all 281 points of `reference/data/erfc.jsonl`;
  its worst error is 7.7e-14 at x = 26.5, the x^2-rounding loss that the
  dataset's tolerance documents as unavoidable. Group 1 is therefore not
  an `erfc` bug: erfc is accurate relative to itself, and 1 - erfc is the
  wrong way to get erf near 0.
- Not checked (no dataset, not part of this family's checks):
  `puruspe::inverf(p)`, which is `inverfc(1 - p)` and so inherits groups
  2 to 4, and additionally rounds 1 - p, which loses all accuracy for
  |p| below about 1e-16.
