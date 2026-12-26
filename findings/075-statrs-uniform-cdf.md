# 075: statrs Uniform cdf and sf return 0 or NaN where the width b - a is above the largest double

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Uniform`,
  methods `cdf` and `sf` of `ContinuousCDF`)
- **Severity:** medium (silently wrong answers: on the support
  (-1e308, 1e308), `cdf(0)` and `sf(0)` are 0 instead of 0.5), plus NaN
  near the ends of such a support
  Was high until part 124 (2026-12-26): a support wider than the largest
  double is needed. A scan of supports with ends of any size from 1e-150 to
  1e150 (part 124, 40,000 values) finds no error (rule in
  [README.md](README.md), "Severity").
- **Status:** approved (Claude, checklist complete, 2026-12-05). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 146 of 1122 points of `reference/data/uniform_cdf.jsonl`
  and 146 of 1122 of `reference/data/uniform_sf.jsonl` (tolerance 1e-13):
  every grid point strictly inside the two supports whose width is above
  the largest double, (-1e308, 1e308) and (-2^1023, 2^1023), 73 points of
  each function on each support. The exact lists are `UNIFORM_CDF` and
  `UNIFORM_SF` in `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).
  `Uniform::new` accepts any finite a < b, so a and b can be up to about
  3.6e308 apart while b - a overflows to inf. statrs then divides by inf:
  `cdf` is (x - a) / inf = 0 (135 points of each function), or
  inf / inf = NaN where x - a (for `sf`, b - x) overflows as well, which
  happens near the far end on (-1e308, 1e308) (11 points of each). The
  points outside the support are right (0 and 1 come before the division).
  Off the grid the same happens at every x strictly inside any support with
  b - a above the largest double, and nowhere else. Every other point
  passes (worst 1.1e-16 for both functions).

The quantile, `inverse_cdf`, has the same overflow and a cancellation of
its own: [finding 076](076-statrs-uniform-inverse-cdf.md).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 075: statrs 0.19.1 Uniform::cdf and sf.
use statrs::distribution::{ContinuousCDF, Uniform};

fn main() {
    // b - a = 2e308 is above the largest double: it overflows to inf.
    let u = Uniform::new(-1e308, 1e308).unwrap();
    println!("A cdf(0)        = {:e}", u.cdf(0.0)); // true 0.5
    println!("B sf(0)         = {:e}", u.sf(0.0)); // true 0.5
    println!("C cdf(8.75e307) = {:e}", u.cdf(8.75e307)); // true 0.9375
    println!("D sf(-8.75e307) = {:e}", u.sf(-8.75e307)); // true 0.9375
    let p = 2f64.powi(1023);
    let u = Uniform::new(-p, p).unwrap();
    println!("E cdf(2^1022)   = {:e}", u.cdf(p / 2.0)); // true 0.75
    println!("F sf(-2^1022)   = {:e}", u.sf(-p / 2.0)); // true 0.75
}
```

Output (debug and release builds alike):

```
A cdf(0)        = 0e0
B sf(0)         = 0e0
C cdf(8.75e307) = NaN
D sf(-8.75e307) = NaN
E cdf(2^1022)   = 0e0
F sf(-2^1022)   = 0e0
```

## Expected

| a, b, x | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| -1e308, 1e308, 0 (`cdf`) | 0 | 0.5 | 0 | 1 |
| -1e308, 1e308, 0 (`sf`) | 0 | 0.5 | 1 | 1 |
| -1e308, 1e308, 8.75e307 (`cdf`) | NaN | 0.9375 | NaN | NaN |
| -1e308, 1e308, -8.75e307 (`sf`) | NaN | 0.9375 | 1 | NaN |
| -2^1023, 2^1023, 2^1022 (`cdf`) | 0 | 0.75 | 0 | 1 |
| -2^1023, 2^1023, -2^1022 (`sf`) | 0 | 0.75 | 1 | 1 |

Second opinion: SciPy (`scipy.stats.uniform` with scale b - a) overflows
the same way and is wrong at every row (its `sf` is 1 - `cdf`), so the
table was checked with Python's exact `fractions`: every value is
(x - a) / (b - a) or (b - x) / (b - a) of exact doubles, and every grid
point of both datasets agrees with the generator's route to 40 digits. In
`reference/tests/test_functions.py` the routes are tested against exact
rationals at every grid point and against quadrature of the density at six
points, one of them on a support whose width overflows.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: mpmath at 50 and 100 digits round to the same
   double at every point (the generator enforces this); the routes, which
   form the differences exactly and round once, are tested against exact
   rationals at every grid point.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random (a, b, x) (Python `random.Random(20261230)`):
   for 15% a = -u max and b = u' max with u, u' uniform in [0.5, 1]
   (max = the largest double, so b - a overflows); otherwise a width
   w = 2^e u with e uniform in [-1050, 1020) and u in [1, 2), a = 0 (30%),
   w times a number uniform in [-4, 4] (40%), uniform in [-1000, 1000]
   (15%) or w times a number uniform in [-1, 0] (15%), b = a + w;
   x = a + t w or b - t w (half each) with t uniform (40%), 2^-u with u
   in [0, 90] (30%) or 1 - 2^-u with u in [0, 52] (30%), kept where x is
   0 or normal. statrs's values come from a release build of a fresh
   project; the truth from exact rationals. `cdf` and `sf` fail 412 points
   each, every one with b - a above the largest double; no point with a
   finite width fails.
5. **Root cause** (from the source, `src/distribution/uniform.rs`): `cdf`
   is `(x - self.min) / (self.max - self.min)` and `sf` is
   `(self.max - x) / (self.max - self.min)` inside the support, and
   `Uniform::new` only checks that min and max are finite and min < max.
   Confirmed with a copy that halves x, a and b first when b - a is not
   finite, (x / 2 - a / 2) / (b / 2 - a / 2): it passes every grid point
   of both datasets (worst 1.2e-16) and all 3,000 random points of each
   function.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 158 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Uniform` | `cdf + sf = 1` | 146 | `PROPERTIES_UNIFORM` |
| `Uniform` | the cdf never decreases | 12 | `PROPERTIES_UNIFORM` |

## Fix

Part 126 (2026-12-26), part 11 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Where max - min overflows, both differences are formed from halves; `sf` is measured from max. No signature changes.

- **On the data:** all 146 points of `uniform_cdf` and 146 of `uniform_sf` pass, worst 1.2e-16.
- **Off the grid** (seeds 12601 and 12602, 8,000 inputs for each function, over the whole range of `f64` and at ordinary sizes; the release with parts 1 to 10 of the patch beside it): `cdf` wrong at 26 before and `sf` at 22, now none, worst 2.7e-16.
- **Speed:** the same.
