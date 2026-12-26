# 080: statrs Empirical inverse_cdf is never the sample quantile

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Empirical`,
  method `inverse_cdf`, which calls the private `Empirical::__inverse_cdf`)
- **Severity:** high (silently wrong answers at every p strictly between 0
  and 1: about 5 digits at best, inf or -inf where the true answer is
  finite, and an endless loop where -inf values carry more than p)
- **Status:** approved (Claude, checklist complete, 2026-12-06). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 453 of 503 points of
  `reference/data/empirical_ppf.jsonl` (tolerance 0): every point with
  0 < p < 1, except the 9 where the true quantile is +inf and statrs
  returns +inf (tagged pole, accepted). The exact list is `EMPIRICAL_PPF`
  in `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Three groups:
  - **Not a sample value** (377 points): the result is the midpoint of a
    bracket after 16 halvings, off by up to 1/2^17 of the bracket width.
    Relative errors from 5.1e-7 (41.600021 instead of 41.6) to 1.4e303
    (-3.05e-5 instead of 0, which has no relative scale). In 215 of them
    the result is below the quantile, where the cdf is still below p.
  - **Infinite instead of finite** (66 points): where the values are
    beyond 2^1023 in size ((1e308, M), (-M, -1e308), (-M, M) with M the
    largest double) the bracket doubles to +-inf and the result is +-inf.
  - **Never returns** (10 points): for (-inf, 1, ..., 9) and every grid
    p below 1/10 (the share of -inf). These quantiles are -inf, tagged
    pole, but no result is never accepted.

  p = 0 and p = 1 pass for every sample (the smallest and largest value).
  `cdf` and `sf` pass every point exactly (451 each).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 080: statrs 0.19.1 Empirical::inverse_cdf is not the sample quantile.
use std::sync::mpsc;
use std::thread;
use std::time::Duration;

use statrs::distribution::{ContinuousCDF, Empirical};

/// `inverse_cdf` on its own thread; None if it has not returned within 10 s.
fn quantile(s: &[f64], p: f64) -> Option<f64> {
    let e: Empirical = s.iter().copied().collect();
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || {
        let _ = tx.send(e.inverse_cdf(p));
    });
    rx.recv_timeout(Duration::from_secs(10)).ok()
}

fn main() {
    let m = f64::MAX;
    let e: Empirical = [5.0, 10.0].into_iter().collect();
    println!("A (5, 10), cdf(5)                  : {}", e.cdf(5.0)); // true 0.5
    println!("B (5, 10), inverse_cdf(0.25)       : {:?}", quantile(&[5.0, 10.0], 0.25)); // true 5
    println!("C (5, 10), inverse_cdf(0.75)       : {:?}", quantile(&[5.0, 10.0], 0.75)); // true 10
    println!("D (2, 2, 5, 10), inverse_cdf(0.1)  : {:?}", quantile(&[2.0, 2.0, 5.0, 10.0], 0.1)); // true 2
    println!("E (0, 1, inf), inverse_cdf(0.25)   : {:?}", quantile(&[0.0, 1.0, f64::INFINITY], 0.25)); // true 0
    println!("F (1e-300, 2e-300), inverse_cdf(0.75): {:?}", quantile(&[1e-300, 2e-300], 0.75)); // true 2e-300
    println!("G (1e308, M), inverse_cdf(0.25)    : {:?}", quantile(&[1e308, m], 0.25)); // true 1e308
    println!("H (-M, -1e308), inverse_cdf(0.75)  : {:?}", quantile(&[-m, -1e308], 0.75)); // true -1e308
    println!("I (-inf, 1..9), inverse_cdf(0.05)  : {:?}", quantile(&[f64::NEG_INFINITY, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0], 0.05)); // true -inf
    println!("J (5, 10), inverse_cdf(0), (1)     : {:?} {:?}", quantile(&[5.0, 10.0], 0.0), quantile(&[5.0, 10.0], 1.0)); // true 5, 10
    std::process::exit(0); // a looping thread never ends
}
```

Output (debug and release builds alike; `None` means no result within
10 s, and that thread is still running when the program exits):

```
A (5, 10), cdf(5)                  : 0.5
B (5, 10), inverse_cdf(0.25)       : Some(5.0000457763671875)
C (5, 10), inverse_cdf(0.75)       : Some(9.999954223632813)
D (2, 2, 5, 10), inverse_cdf(0.1)  : Some(1.999969482421875)
E (0, 1, inf), inverse_cdf(0.25)   : Some(-3.0517578125e-5)
F (1e-300, 2e-300), inverse_cdf(0.75): Some(3.0517578125e-5)
G (1e308, M), inverse_cdf(0.25)    : Some(inf)
H (-M, -1e308), inverse_cdf(0.75)  : Some(-inf)
I (-inf, 1..9), inverse_cdf(0.05)  : None
J (5, 10), inverse_cdf(0), (1)     : Some(5.0) Some(10.0)
```

## Expected

| s, p | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| (5, 10), 0.25 | 5.0000457763671875 | 5 | 5 | 9.2e-6 |
| (5, 10), 0.75 | 9.999954223632813 | 10 | 10 | 4.6e-6 |
| (2, 2, 5, 10), 0.1 | 1.999969482421875 | 2 | 2 | 1.5e-5 |
| (21.3, 38.4, 12.7, 41.6), 0.9 | 41.60002136230469 | 41.6 | 41.6 | 5.1e-7 |
| (0, 1, inf), 0.25 | -3.0517578125e-5 | 0 | 0 | 1.4e303 |
| (1e-300, 2e-300), 0.75 | 3.0517578125e-5 | 2e-300 | 2e-300 | 1.5e295 |
| (-1e300, 1e300), 0.25 | -9.999919966758817e299 | -1e300 | -1e300 | 8.0e-6 |
| (1e308, M), 0.25 | inf | 1e308 | 1e308 | inf |
| (-M, -1e308), 0.75 | -inf | -1e308 | -1e308 | inf |
| (-M, M), 0.75 | inf | M | M | inf |
| (-inf, 1, ..., 9), 0.05 | no result (loops forever) | -inf | -inf | none (no result) |

M is the largest double, 1.7976931348623157e308.

The true value: the quantile Q(p) = inf{x : F(x) >= p} of the empirical
cdf F(x) = #{i : s_i <= x} / n is the k-th smallest value, k the smallest
whole number with k / n >= p (0 < p <= 1), and the smallest value at
p = 0 (the lower end of the support, as for `uniform_ppf` and
`dirac_ppf`). It is always a sample value, an exact double, so the
tolerance is 0. The route `empirical_quantile` (exact fractions) is
tested in `reference/tests/test_functions.py` against the definition (the
smallest x of a dense test set with F(x) >= p, F from exact counts) and
against a sorted-rank route; every grid p is at least 1e-9 (relative)
away from the steps j / n, so the answer does not depend on the last bit
of p. mpmath agrees at 50 and 100 digits (the value is a double).

Second opinion: NumPy's `quantile(s, p, method="inverted_cdf")`, the
inverse of the empirical cdf, gives the true value at every one of the
483 evaluated grid points (it returns -inf at the -inf quantiles too).

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode, same output).
2. **Arbiter checked**: the values are exact fractions and sample values;
   mpmath at 50 and 100 digits gives the same double (the generator
   enforces this); the route is tested against the definition and the
   sorted ranks (above).
3. **Second opinion**: NumPy's inverted-cdf quantile, see "Expected".
4. **Off-grid**: 2,000 random (s, p) (Python `random.Random(20261236)`):
   n uniform in 1..20; each value a whole number in -5..5 (25%, so ties),
   uniform in [-10, 10] (25%), +-10^u with u uniform in [-323, 308.25]
   (25%), a random finite bit pattern (15%), or one of 0, -0, +-5e-324,
   +-M, +-inf (10%); p uniform (40%), 10^-u with u in [0, 323] (20%),
   1 - 10^-u with u in [0, 16] (20%), 0 or 1 (5%), or 1/2 + w 10^-u with
   w in [-1, 1] and u in [1, 17] (15%). Release build of a fresh project.
   60 points within 1e-9 of a step were left out. Of the other 1,940:
   statrs is right at the 99 with p in {0, 1} and at the 57 whose quantile
   is +inf (it returns +inf). At every other point it is wrong: 1,625
   finite results that are not the quantile (the smallest relative error
   is 1.1e-8; 870 of them below the quantile), 114 infinite results where
   the quantile is finite, and 45 endless loops (every one has -inf values
   carrying more than p; a copy of the method with its bracketing loops
   capped at 1,000,000 doublings hit the cap at all 45, and the copy gives
   statrs's own result at the other 1,895). Also 3,000 random (s, x)
   (`random.Random(20261237)`, the same samples, x a value, a neighbouring
   double or random): `cdf` and `sf` are the exact count over n, correctly
   rounded, at every point (699 samples with an infinite value).
5. **Root cause** (from the source, `src/distribution/empirical.rs`):
   `Empirical` overrides `inverse_cdf` with its private `__inverse_cdf`, a
   copy of an older default bisection (the default in `mod.rs` has since
   changed; `Empirical` keeps its copy). For 0 < p < 1 it starts from
   [-2, 2], doubles `low` while `cdf(low) > p` and `high` while
   `cdf(high) < p`, then halves the bracket exactly 16 times and returns
   its midpoint. So:
   - the answer is a midpoint, never a sample value: the cdf is a step
     function, so the bracket closes on a jump at s_(k), with `high` at or
     above it and `low` below, and the midpoint is up to 1/2^17 of the
     starting width away (about 3e-5 for values inside [-2, 2], 5 digits
     for larger ones), on either side of s_(k). Below it F is still
     below p (as at (2, 2, 5, 10), p = 0.1, where `high` stays at 2);
   - the doublings pass 2^1023 and give +-inf for values beyond it, and
     then the midpoint is +-inf too;
   - with -inf values carrying more than p, `cdf(low)` stays above p at
     every `low`, -inf included, so the first loop never ends (as in
     finding 079 for `Dirac`).

   Confirmed with a copy (scan program above): returning the k-th smallest
   value (walk the sorted values and stop at the first whose count over n,
   one double division, reaches p; the smallest value at p = 0) gives the
   true quantile at all 1,940 random points and at every grid point.
   `Empirical`'s `rand` sampling calls the same `__inverse_cdf`, so its
   random draws are not sample values either (from the source; sampling
   is not checked here).

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 140 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Empirical` | `inverse_cdf(cdf(x))` round trip | 140 | `PROPERTIES_EMPIRICAL` |

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). `inverse_cdf` walks the sorted data and returns the first value whose cdf reaches p, so it is always a data point and always returns. The random draws used the same bisection and are data points now. No signature changes.

- **On the data:** all 453 points pass, exactly. The round trips pass too.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it), samples of up to 20 values with infinities: none of 29,641 quantiles is wrong; the release is wrong at 23,654 (samples with an infinite value were not given to it, because it may not return).
- **Speed:** 10 ns instead of 245 for 4 values, 1.4 us instead of 20 for 1,000.
- **Changed in kind:** a p outside [0, 1] panics, as in the other quantiles.
