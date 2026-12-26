# 076: statrs Uniform inverse_cdf returns inf where b - a overflows, and loses digits where (b - a) p + a cancels

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Uniform`,
  method `inverse_cdf` of `ContinuousCDF`)
- **Severity:** high (silently wrong answers: on the support (-1, 9),
  `inverse_cdf(0.1)` is 0 instead of 5.6e-17; on (-1e10, 1),
  `inverse_cdf(1 - 1e-15)` is 0.99999046 instead of 0.99999001), plus inf
  for every p strictly between 0 and 1 where b - a overflows
- **Status:** approved (Claude, checklist complete, 2026-12-05). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 58 of 406 points of `reference/data/uniform_ppf.jsonl`
  (tolerance 1e-13). The exact list is `UNIFORM_PPF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Two causes:
  1. **b - a overflows** (54 grid points). `Uniform::new` accepts any
     finite a < b, so on (-1e308, 1e308) and (-2^1023, 2^1023) the width is
     inf, and (b - a) p + a is inf for every p strictly between 0 and 1
     (27 points on each support), also at p = 1/2, where the true quantile
     is 0. p = 0 and p = 1 return a and b and are right. This is the same
     overflow as in `cdf` and `sf` ([finding 075](075-statrs-uniform-cdf.md)).
  2. **(b - a) p + a cancels** (4 grid points). The product is rounded
     (about 1.1e-16 of itself) before a is added; where the quantile Q is
     much smaller than |a|, that rounding becomes a relative error of about
     1.1e-16 (|a| / |Q|). On (-1, 9) at p = 0.1 and on (-1, 2) at p = 1/3
     (the doubles nearest them) the true quantile is +-5.6e-17 and statrs
     returns 0; on (-1e10, 1) it returns 0 instead of -8.3e-8 at
     p = 1 - 1e-10 and is 4.6e-7 off at p = 1 - 1e-15. The error passes
     1e-13 once |a| / |Q| is above about 1,000 (a further grid point, (-1e10, 1)
     at p = 1 - 1e-5, passes at 8.1e-14).
  Every other point passes (worst 8.1e-14, the point above).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 076: statrs 0.19.1 Uniform::inverse_cdf.
use statrs::distribution::{ContinuousCDF, Uniform};

fn main() {
    // a + (b - a) p cancels where the quantile is much smaller than |a|.
    let u = Uniform::new(-1.0, 9.0).unwrap();
    println!("A (-1, 9),   p = 0.1         : {:e}", u.inverse_cdf(0.1)); // true 5.551115123125783e-17
    let u = Uniform::new(-1.0, 2.0).unwrap();
    println!("B (-1, 2),   p = 1/3         : {:e}", u.inverse_cdf(1.0 / 3.0)); // true -5.551115123125783e-17
    let u = Uniform::new(-1e10, 1.0).unwrap();
    println!("C (-1e10, 1), p = 1 - 1e-10  : {:e}", u.inverse_cdf(1.0 - 1e-10)); // true -8.284037100736441e-8
    println!("D (-1e10, 1), p = 1 - 1e-15  : {:e}", u.inverse_cdf(1.0 - 1e-15)); // true 9.999900079927774e-1
    // b - a = 2e308 is above the largest double: it overflows to inf.
    let u = Uniform::new(-1e308, 1e308).unwrap();
    println!("E (-1e308, 1e308), p = 1e-300: {:e}", u.inverse_cdf(1e-300)); // true -1e308
    println!("F (-1e308, 1e308), p = 0.5   : {:e}", u.inverse_cdf(0.5)); // true 0
}
```

Output (debug and release builds alike):

```
A (-1, 9),   p = 0.1         : 0e0
B (-1, 2),   p = 1/3         : 0e0
C (-1e10, 1), p = 1 - 1e-10  : 0e0
D (-1e10, 1), p = 1 - 1e-15  : 9.999904632568359e-1
E (-1e308, 1e308), p = 1e-300: inf
F (-1e308, 1e308), p = 0.5   : inf
```

## Expected

| a, b, p | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| -1, 9, 0.1 | 0 | 5.551115123125783e-17 | 0 | 1 |
| -1, 2, 0.3333333333333333 | 0 | -5.551115123125783e-17 | 0 | 1 |
| -1e10, 1, 0.9999999999 | 0 | -8.284037100736441e-8 | 0 | 1 |
| -1e10, 1, 0.999999999999999 | 0.9999904632568359 | 0.9999900079927774 | 0.9999904632568359 | 4.6e-7 |
| -1e308, 1e308, 1e-300 | inf | -1e308 | inf | inf |
| -1e308, 1e308, 0.5 | inf | 0 | inf | inf |

Second opinion: SciPy (`scipy.stats.uniform` with scale b - a) uses the
same formula and is wrong at every row, so the table was checked with
Python's exact `fractions`: Q = a + (b - a) p of the exact doubles (the
true value of row 1 is 10 times the double nearest 0.1, minus 1, which is
2^-54 exactly), and every grid point agrees with the generator's route to
40 digits and satisfies F(Q) = p exactly. In
`reference/tests/test_functions.py` the route is tested against exact
rationals at every grid point, and a careful method (below) is tested to
stay within 1 ulp everywhere on the grid.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: mpmath at 50 and 100 digits round to the same
   double at every point (the generator enforces this); the route forms
   b - a and the product exactly and rounds once, and is tested against
   exact rationals at every grid point.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 2,000 random (a, b, p) (Python `random.Random(20261231)`):
   (a, b) as in [finding 075](075-statrs-uniform-cdf.md); p uniform
   (40%), 10^-u with u uniform in [0, 300] (20%), 1 - 10^-u with u in
   [0, 15] (20%), or (20%) the probability -a / (b - a) where the quantile
   is 0 (when a < 0 < b and the width is finite; otherwise uniform) times
   1 + v 10^-u with v uniform in [-1, 1] and u in [0, 16]. statrs's values
   come from a release build of a fresh project; the truth from exact
   rationals. 363 points fail: 300 with b - a above the largest double
   (cause 1) and 63 where (|a| + (b - a) p) / |Q| is above 400 (cause 2;
   the smallest such ratio among them is 7,950). No other point fails.
5. **Root cause** (from the source, `src/distribution/uniform.rs`):
   `inverse_cdf` is `(self.max - self.min) * p + self.min` for p strictly
   between 0 and 1. Confirmed with a copy that halves a and b first when
   b - a is not finite, forms b - a exactly as a two-sum (w plus its
   rounding error e) and returns `w.mul_add(p, a) + e * p`, doubled back:
   it passes every grid point (all exactly) and all 2,000 random points.

## Fix

Part 126 (2026-12-26), part 11 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). p (max - min) + min is formed with one rounding of the sum and the exact width in two doubles, and from halves where max - min overflows. p = 0 and p = 1 give the ends themselves. No signature changes.

- **On the data:** all 58 points of `uniform_ppf` pass, exactly.
- **Off the grid** (seeds 12601 and 12602, 8,000 inputs for each function, over the whole range of `f64` and at ordinary sizes; the release with parts 1 to 10 of the patch beside it): 21 wrong before, none now, worst 2.2e-16.
- **Speed:** 4 ns instead of 2.
