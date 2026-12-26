# 074: statrs Triangular inverse_cdf returns inf, 0 or the wrong end where products overflow or underflow, and loses digits where b minus a square root cancels

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Triangular`,
  method `inverse_cdf` of `ContinuousCDF`)
- **Severity:** high (silently wrong answers: with a = 0, b = 1, mode
  c = 0, `inverse_cdf(1e-20)` is 0 instead of 5e-21 and `inverse_cdf(1e-10)`
  is 8.3e-8 off; with b = 2^1000, mode 2^999, `inverse_cdf(0.4)` is inf
  instead of 4.8e300; with b = 2^-1000, mode 2^-1001, `inverse_cdf(0.6)` is
  b, the end of the support, instead of 5.2e-302)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 97 of 377 points of `reference/data/triang_ppf.jsonl`
  (tolerance 1e-13). The exact list is `TRIANG_PPF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Two causes:
  1. **Products leave the double range** (89 grid points). statrs forms
     a + sqrt((c - a)(b - a) p) below the mode's probability
     (c - a) / (b - a) and b - sqrt((b - a)(b - c)(1 - p)) above it, with
     the product under the root as written. Where the width is above about
     2^511 the product overflows and the result is inf or -inf (b = 2^1000,
     mode 2^999, and a = -2^1023, b = 2^1023, where b - a itself
     overflows: all 29 points of each, p = 0 and 1 included, where the
     quantile is a or b). Where the width is below about 2^-511 the product
     underflows to 0, so the result is a below the mode's probability and
     b above it (b = 2^-1000, mode 2^-1001: 23 of 29 points, up to the
     whole width off); where only a small p makes it underflow, the result
     is a or loses digits (b = 2^-500, mode 2^-502, p from 1e-300 to 1e-20:
     5 points; p = 5e-324 for a = 0, b = 1 with the mode at 1/2, 2^-30 and
     1 - 2^-30: 3 points).
  2. **b minus a square root cancels** (8 grid points). Above the mode's
     probability the quantile is b - sqrt(..). Where it is near a (the
     mode at or near a, small p), that subtraction cancels and the square
     root's rounding becomes a relative error of about 1.1e-16 b / (Q - a)
     for a = 0: with a = 0, b = 1, c = 0, `inverse_cdf(p)` is 0 for every
     p up to about 1e-16 (1e-300, 1e-100, 1e-50 and 1e-20 on the grid),
     8.3e-8 off at p = 1e-10, 2.3e-10 at p = 2^-30 and 5.7e-12 at
     p = 1e-5; with the mode 2^-30 above a, 6.4e-12 off at p = 1e-5. The
     error passes 1e-13 once Q - a is below about 1e-3 of the width.
  Every other point passes (worst 8.5e-14, at a = 0, b = 1, c = 0,
  p = 0.001: the same cancellation, just inside the tolerance).

`cdf` and `sf` fail for the same two kinds of cause in their own
formulas: [finding 073](073-statrs-triangular-cdf.md).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 074: statrs 0.19.1 Triangular::inverse_cdf.
use statrs::distribution::{ContinuousCDF, Triangular};

fn main() {
    let p = |e: i32| 2f64.powi(e);
    // b - sqrt(...) cancels where the quantile is near a = 0.
    let t = Triangular::new(0.0, 1.0, 0.0).unwrap();
    println!("A q(1e-20) = {:e}", t.inverse_cdf(1e-20)); // true 5e-21
    println!("B q(1e-10) = {:e}", t.inverse_cdf(1e-10)); // true 5.000000000125e-11
    let t = Triangular::new(0.0, 1.0, p(-30)).unwrap();
    println!("C q(1e-5)  = {:e}", t.inverse_cdf(1e-5)); // true 5.000478159021604e-6
    // (c - a)(b - a) p underflows.
    let t = Triangular::new(0.0, 1.0, 0.5).unwrap();
    println!("D q(5e-324) = {:e}", t.inverse_cdf(5e-324)); // true 1.5717277847026288e-162
    let t = Triangular::new(0.0, p(-500), p(-502)).unwrap();
    println!("E q(1e-100) = {:e}", t.inverse_cdf(1e-100)); // true 1.5274681817498024e-201
    let t = Triangular::new(0.0, p(-1000), p(-1001)).unwrap();
    println!("F q(0.5)   = {:e}", t.inverse_cdf(0.5)); // true 4.6663180925160944e-302 (the mode)
    // The product overflows.
    let t = Triangular::new(0.0, p(1000), p(999)).unwrap();
    println!("G q(0.4)   = {:e}", t.inverse_cdf(0.4)); // true 4.7919321682892267e300
    let t = Triangular::new(-p(1023), p(1023), p(1022)).unwrap();
    println!("H q(0.4)   = {:e}", t.inverse_cdf(0.4)); // true 8.579051400510924e306
}
```

Output (debug and release builds alike):

```
A q(1e-20) = 0e0
B q(1e-10) = 5.000000413701855e-11
C q(1e-5)  = 5.00047815898963e-6
D q(5e-324) = 0e0
E q(1e-100) = 0e0
F q(0.5)   = 9.332636185032189e-302
G q(0.4)   = inf
H q(0.4)   = -inf
```

## Expected

| a, b, c, p | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| 0, 1, 0, 1e-20 | 0 | 5e-21 | 0 | 1 |
| 0, 1, 0, 1e-10 | 5.000000413701855e-11 | 5.000000000125e-11 | 5.000000413701855e-11 | 8.3e-8 |
| 0, 1, 2^-30, 1e-5 | 5.00047815898963e-6 | 5.000478159021604e-6 | 5.00047815898963e-6 | 6.4e-12 |
| 0, 1, 1/2, 5e-324 | 0 | 1.5717277847026288e-162 | 0 | 1 |
| 0, 2^-500, 2^-502, 1e-100 | 0 | 1.5274681817498024e-201 | 1.5274681817498024e-201 | 1 |
| 0, 2^-1000, 2^-1001, 0.5 | 9.332636185032189e-302 | 4.6663180925160944e-302 | 4.6663180925160944e-302 | 1 |
| 0, 2^1000, 2^999, 0.4 | inf | 4.7919321682892267e300 | 4.7919321682892267e300 | inf |
| -2^1023, 2^1023, 2^1022, 0.4 | -inf | 8.579051400510924e306 | inf | inf |

Second opinion: SciPy (`scipy.stats.triang.ppf`, which standardises first)
agrees with mpmath in rows 5, 6 and 7. In rows 1 to 4 it uses the same
formulas and is wrong too, and in row 8 its width b - a overflows. So
every row, and every grid point, was also computed by a second mpmath
route: the naive formulas a + sqrt((c - a)(b - a) p) and
b - sqrt((b - a)(b - c)(1 - p)) at 2400 bits, where their cancellation
(at most about 2^1075, at p = 5e-324) is far inside the precision; they
agree with the generator's route (which forms both Q - a and b - Q from
positive terms) to 40 digits, and the cdf route at the result gives back
p. In `reference/tests/test_functions.py` both checks run at every grid
point.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: mpmath at 50 and 100 digits round to the same
   double at every point (the generator enforces this); the route is
   tested as above.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 2,000 random (a, b, c, p) (Python
   `random.Random(20261229)`), with a, b and c drawn as in finding 073's
   scan; p uniform in (0, 1) for 40%, 10^-u with u uniform in [0, 320]
   for 30%, 1 - 2^-u with u in [1, 53] for 30%. statrs's values come from
   a release build of a fresh project; the truth from the generator's
   route at 50 digits. 2 points are left out where even a careful method
   cancels (the location a against Q - a, by a factor above 100: the true
   quantile is far closer to 0 than a). `inverse_cdf` fails 1,021 of the
   other 1,998, every one from these causes, read from statrs's own
   intermediates: the product under the root not finite, below the
   smallest normal double, or 0 although its factors are not (984), or
   the result much closer to 0 than the end it is subtracted from (37).
   The sampling leans on extreme widths, so cause 1 dominates.
5. **Root cause** (from the source, `src/distribution/triangular.rs`):
   `inverse_cdf` is `a + ((c - a) * (b - a) * p).sqrt()` for
   p < (c - a) / (b - a) and `b - ((b - a) * (b - c) * (1.0 - p)).sqrt()`
   above. Confirmed with a copy that takes the square root of each factor
   separately, forms the other side as w ((c - a) + (b - c) p) / (w + e)
   (or w ((b - c) + (c - a)(1 - p)) / (w + d)) with the ratio first, uses
   whichever of a + d and b - e adds the smaller term, and halves the
   inputs first when they are above 2^1000: it passes every grid point and
   all 1,998 random points.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 14 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Triangular` | `inverse_cdf(cdf(x))` round trip | 14 | `PROPERTIES_TRIANGULAR` |

## Fix

Part 126 (2026-12-26), part 11 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The distance is measured from the nearer end, with square roots taken one factor at a time and the end added with a fused multiply-add; where max - min overflows, all numbers are halved. No signature changes.

- **On the data:** all 97 points of `triang_ppf` pass, worst 4.9e-16.
- **Off the grid** (seeds 12601 and 12602, 8,000 inputs for each function, over the whole range of `f64` and at ordinary sizes; the release with parts 1 to 10 of the patch beside it): 2,182 wrong before, none now, worst 1.2e-14.
- **Speed:** 9 ns instead of 3.
