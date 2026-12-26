# 073: statrs Triangular cdf and sf return NaN or 0 where products overflow or underflow, and lose digits where 1 minus a ratio cancels

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Triangular`,
  methods `cdf` and `sf` of `ContinuousCDF`)
- **Severity:** high (silently wrong answers: with a = 0, b = 1, mode
  c = 0, `cdf(1e-17)` is 0 instead of 2e-17; with b = 2^-500, mode
  2^-502, `cdf(2^-540)` is 0 instead of 3.3e-24), plus NaN at every point
  inside the support for widths beyond about 2^+-511
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 239 of 1115 points of `reference/data/triang_cdf.jsonl`
  and 239 of 1115 of `reference/data/triang_sf.jsonl` (tolerance 1e-13).
  The exact lists are `TRIANG_CDF` and `TRIANG_SF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Two causes:
  1. **Products leave the double range** (236 grid points of each
     function). statrs forms (x - a)^2 / ((b - a)(c - a)) below the mode
     and (b - x)^2 / ((b - a)(b - c)) above it as written. Where the width
     b - a is above about 2^511 (1.3e154), the denominator overflows to inf
     and the result is inf / inf = NaN or 0 (b = 2^1000, mode 2^999: all
     79 points inside the support); where b - a itself overflows
     (a = -2^1023, b = 2^1023) the same happens (79 points). Where the
     width is below about 2^-511, the denominator underflows to 0 and the
     result is NaN (0 / 0) or inf (b = 2^-1000, mode 2^-1001: 76 points);
     and where only the square underflows, the result is 0 or loses its
     digits (b = 2^-500, mode 2^-502, x = 2^-540: 0 instead of 3.3e-24;
     2 points). Off the grid the same happens wherever a square or product
     of two differences is above the largest double or below the smallest
     normal one, also with ordinary results (0.5 at the mode).
  2. **1 minus a ratio cancels** (3 grid points of each). `cdf` above the
     mode is 1 - (b - x)^2 / ((b - a)(b - c)), and `sf` below it is
     1 - (x - a)^2 / ((b - a)(c - a)). Where that result is small, the
     subtraction cancels and the ratio's rounding (about 1.1e-16) becomes
     a relative error of about 1.1e-16 / F: with the mode at a (a = 0,
     b = 1, c = 0) `cdf(2^-30)` is 4.7e-10 off and `cdf(2^-40)` 4.5e-13 off
     on the grid, `cdf(1e-17)` is 0 off the grid (1 - x rounds to 1); with
     the mode 2^-30 above a, `cdf(2^-20)` is 4.6e-13 off. `sf` is the
     mirror image (mode at or near b). The error passes 1e-13 once the
     result is below about 1e-3, which needs the mode within about 1e-3
     (relative to the width) of that end.
  Every other point passes (worst 8.9e-16 for both functions).

The quantile, `inverse_cdf`, has the same two kinds of cause in its own
formula: [finding 074](074-statrs-triangular-inverse-cdf.md).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 073: statrs 0.19.1 Triangular::cdf and sf.
use statrs::distribution::{ContinuousCDF, Triangular};

fn main() {
    let p = |e: i32| 2f64.powi(e);
    // "1 - ..." cancels where the result is small: the mode at or near a (cdf)
    // or b (sf).
    let t = Triangular::new(0.0, 1.0, 0.0).unwrap();
    println!("A cdf(2^-30)  = {:e}", t.cdf(p(-30))); // true 1.8626451483635953e-9
    println!("B cdf(1e-17)  = {:e}", t.cdf(1e-17)); // true 2e-17 (to 17 digits)
    let t = Triangular::new(0.0, 1.0, p(-30)).unwrap();
    println!("C cdf(2^-20)  = {:e}", t.cdf(p(-20))); // true 1.9064164025186714e-6
    let t = Triangular::new(0.0, 1.0, 1.0).unwrap();
    println!("D sf(1-2^-40) = {:e}", t.sf(1.0 - p(-40))); // true 1.8189894035450293e-12
    // (x - a)^2 underflows to 0.
    let t = Triangular::new(0.0, p(-500), p(-502)).unwrap();
    println!("E cdf(2^-540) = {:e}", t.cdf(p(-540))); // true 3.308722450212111e-24
    // (b - a)(c - a) underflows to 0: 0 / 0.
    let t = Triangular::new(0.0, p(-1000), p(-1001)).unwrap();
    println!("F cdf(mode)   = {:e}", t.cdf(p(-1001))); // true 0.5
    // (b - a)(c - a) overflows: inf / inf.
    let t = Triangular::new(0.0, p(1000), p(999)).unwrap();
    println!("G cdf(mode)   = {:e}", t.cdf(p(999))); // true 0.5
    // b - a overflows.
    let t = Triangular::new(-p(1023), p(1023), p(1022)).unwrap();
    println!("H cdf(0)      = {:e}", t.cdf(0.0)); // true 1/3 = 0.3333333333333333
    println!("I sf(0)       = {:e}", t.sf(0.0)); // true 2/3 = 0.6666666666666666
}
```

Output (debug and release builds alike):

```
A cdf(2^-30)  = 1.862645149230957e-9
B cdf(1e-17)  = 0e0
C cdf(2^-20)  = 1.9064164025195396e-6
D sf(1-2^-40) = 1.8189894035458565e-12
E cdf(2^-540) = 0e0
F cdf(mode)   = NaN
G cdf(mode)   = NaN
H cdf(0)      = NaN
I sf(0)       = NaN
```

## Expected

| a, b, c, x | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| 0, 1, 0, 2^-30 (`cdf`) | 1.862645149230957e-9 | 1.8626451483635953e-9 | 1.8626451483635953e-9 | 4.7e-10 |
| 0, 1, 0, 1e-17 (`cdf`), off the grid | 0 | 2e-17 | 2e-17 | 1 |
| 0, 1, 2^-30, 2^-20 (`cdf`) | 1.9064164025195396e-6 | 1.9064164025186714e-6 | 1.9064164025186714e-6 | 4.6e-13 |
| 0, 1, 1, 1 - 2^-40 (`sf`) | 1.8189894035458565e-12 | 1.8189894035450293e-12 | 1.8189894035458565e-12 | 4.5e-13 |
| 0, 2^-500, 2^-502, 2^-540 (`cdf`) | 0 | 3.308722450212111e-24 | 3.308722450212111e-24 | 1 |
| 0, 2^-1000, 2^-1001, 2^-1001 (`cdf`) | NaN | 0.5 | 0.5 | NaN |
| 0, 2^1000, 2^999, 2^999 (`cdf`) | NaN | 0.5 | 0.5 | NaN |
| -2^1023, 2^1023, 2^1022, 0 (`cdf`) | NaN | 0.3333333333333333 | 0 | NaN |
| -2^1023, 2^1023, 2^1022, 0 (`sf`) | NaN | 0.6666666666666666 | 1 | NaN |

Second opinion: SciPy (`scipy.stats.triang`, which standardises first)
agrees with mpmath in rows 1, 2, 3, 5, 6 and 7. In row 4 SciPy subtracts
the same way and is wrong too; in rows 8 and 9 its width b - a
overflows. Every true value is a rational function of the exact inputs,
so the table was also checked with Python's exact `fractions` (the naive
formulas, which are exact in rationals): every grid point of both
datasets agrees with the generator's route to 40 digits, and the
off-grid row 2 is 2e-17 - 1e-34 exactly. In `reference/tests/test_functions.py` the routes are
tested against exact rationals at every grid point and against quadrature
of the density at six points.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: mpmath at 50 and 100 digits round to the same
   double at every point (the generator enforces this); the routes, which
   use positive terms only, are tested against exact rationals at every
   grid point.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random (a, b, c, x) (Python
   `random.Random(20261228)`): width w = 2^e u with e uniform in
   [-1050, 1050) and u in [1, 2) (above 2^1020: 2^1023 times a factor in
   [0.5, 2)); a = 0 for 40%, w times a number uniform in [-4, 4] for 40%,
   uniform in [-1000, 1000] for 20%; the mode's position (c - a) / w is 0
   (20%), 1 (10%), 2^-u with u uniform in [5, 60] (15%), 1 - 2^-u with u
   in [5, 52] (15%) or uniform in [0, 1] (40%); x = a + t w or b - t w
   (half each) with t uniform (40%), 2^-u with u in [0, 90] (30%) or
   1 - 2^-u with u in [0, 52] (30%), kept where x is 0 or normal. statrs's
   values come from a release build of a fresh project; the truth from
   exact rationals. `cdf` fails 1,473 points and `sf` 1,403, every one
   from these causes, read from statrs's own intermediates: a product or
   square that is not finite or below the smallest normal double, or a
   zero square, (1,380 and 1,365), or the "1 - ratio" branch with a ratio
   above 1/2 (93 and 38). The sampling leans on extreme widths, so cause 1
   dominates; cause 2 appears at every width.
5. **Root cause** (from the source, `src/distribution/triangular.rs`):
   `cdf` is `(x - a) * (x - a) / ((b - a) * (c - a))` for x <= c and
   `1.0 - (b - x) * (b - x) / ((b - a) * (b - c))` for c < x < b; `sf` is
   `1.0 - ((x - a) * (x - a) / ((b - a) * (c - a)))` and
   `(b - x) * (b - x) / ((b - a) * (b - c))`. Confirmed with a copy that
   forms the small tail as a product of ratios at most 1,
   ((x - a) / w)((x - a) / (c - a)), the other tail from positive terms,
   (c - a) / w + ((x - c) / w)(((b - c) + (b - x)) / (b - c)), and halves
   the inputs first when they are above 2^1000: it passes every grid point
   of both datasets and all 3,000 random points of each function.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 471 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Triangular` | `cdf + sf = 1` | 234 | `PROPERTIES_TRIANGULAR` |
| `Triangular` | the cdf never decreases | 237 | `PROPERTIES_TRIANGULAR` |

## Fix

Part 126 (2026-12-26), part 11 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Each side is a product of two quotients instead of a quotient of two products, so nothing under- or overflows alone, and above the mode the cdf is a sum of positive terms instead of 1 minus the other side. `sf` is the cdf of the mirror image. Where max - min overflows, all four numbers are halved. No signature changes.

- **On the data:** all 239 points of `triang_cdf` and 239 of `triang_sf` pass, worst 2.2e-16.
- **Off the grid** (seeds 12601 and 12602, 8,000 inputs for each function, over the whole range of `f64` and at ordinary sizes; the release with parts 1 to 10 of the patch beside it): `cdf` wrong at 1,638 before and `sf` at 1,995, now none, worst 4.8e-16.
- **Speed:** 3 ns instead of 1.
