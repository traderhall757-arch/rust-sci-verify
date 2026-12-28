# 079: statrs Dirac inverse_cdf never returns for a point mass at -inf

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Dirac`,
  method `inverse_cdf`: the default of `ContinuousCDF`, which `Dirac` does
  not override)
- **Severity:** high (an endless loop: the call never returns, for every
  p strictly between 0 and 1, at a parameter that `Dirac::new` accepts)
  **Kept high in part 124** (2026-12-26): the rule on extreme numbers
  ([README.md](README.md), "Severity") speaks of sizes, and infinity is
  not one (owner, 2026-12-28, question 27 in `docs/status.md`: "Keep both high").
- **Status:** approved (Claude, checklist complete, 2026-12-05). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 25 of 513 points of `reference/data/dirac_ppf.jsonl`
  (tolerance 0): v = -inf with every grid p strictly between 0 and 1. The
  exact list is `DIRAC_PPF` in `crates/check-statrs/src/expected.rs`, the
  report is [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md).
  `Dirac::new` rejects only NaN (statrs's own tests construct `Dirac(inf)`),
  so v = -inf is an accepted parameter; its cdf is 1 and its sf 0 at every
  finite x (statrs gets both right), and its quantile is -inf at every p.
  At p = 0 and p = 1 statrs returns -inf (right; these points are tagged
  pole because the quantile is infinite, and an infinity is accepted
  there). Every other v on the grid, +inf included, passes every p exactly
  (the answer is v itself).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 079: statrs 0.19.1 Dirac::inverse_cdf never returns for v = -inf.
use std::sync::mpsc;
use std::thread;
use std::time::Duration;

use statrs::distribution::{ContinuousCDF, Dirac};

/// `inverse_cdf` on its own thread; None if it has not returned within 10 s.
fn quantile(v: f64, p: f64) -> Option<f64> {
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || {
        let _ = tx.send(Dirac::new(v).unwrap().inverse_cdf(p));
    });
    rx.recv_timeout(Duration::from_secs(10)).ok()
}

fn main() {
    // Dirac::new accepts every v but NaN, and cdf/sf are right at v = -inf.
    let d = Dirac::new(f64::NEG_INFINITY).unwrap();
    println!("A v = -inf, cdf(0)               : {}", d.cdf(0.0)); // true 1
    println!("B v = -inf, inverse_cdf(0)       : {:?}", quantile(f64::NEG_INFINITY, 0.0)); // true -inf
    println!("C v = -inf, inverse_cdf(1)       : {:?}", quantile(f64::NEG_INFINITY, 1.0)); // true -inf
    println!("D v = -inf, inverse_cdf(0.5)     : {:?}", quantile(f64::NEG_INFINITY, 0.5)); // true -inf
    println!("E v = -inf, inverse_cdf(1e-300)  : {:?}", quantile(f64::NEG_INFINITY, 1e-300)); // true -inf
    println!("F v = inf,  inverse_cdf(0.5)     : {:?}", quantile(f64::INFINITY, 0.5)); // true inf
    println!("G v = 3,    inverse_cdf(0.5)     : {:?}", quantile(3.0, 0.5)); // true 3
    std::process::exit(0); // the looping threads never end
}
```

Output (debug and release builds alike; `None` means no result within
10 s, and the thread is still running at 100% of a CPU when the program
exits):

```
A v = -inf, cdf(0)               : 1
B v = -inf, inverse_cdf(0)       : Some(-inf)
C v = -inf, inverse_cdf(1)       : Some(-inf)
D v = -inf, inverse_cdf(0.5)     : None
E v = -inf, inverse_cdf(1e-300)  : None
F v = inf,  inverse_cdf(0.5)     : Some(inf)
G v = 3,    inverse_cdf(0.5)     : Some(3.0)
```

## Expected

| v, p | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| -inf, 0.5 | no result (loops forever) | -inf | -inf | none (no result) |
| -inf, 1e-300 | no result (loops forever) | -inf | -inf | none (no result) |
| -inf, 0.999999999999999 | no result (loops forever) | -inf | -inf | none (no result) |
| -inf, 0 | -inf | -inf | -inf | 0 |
| inf, 0.5 | inf | inf | inf | 0 |

The true value: the quantile Q(p) = inf{x : F(x) >= p}. For v = -inf,
F(x) = 1 at every real x, so the set is the whole line and Q(p) = -inf for
every 0 < p <= 1 (and the lower end of the support, -inf, at p = 0). The
generator tags these points `pole` by its rule for an infinite quantile
(as `gamma_ppf` at p = 1), so mpmath is not evaluated there; the route
`_mp_dirac_ppf` returns v and is tested in
`reference/tests/test_functions.py` against the definition (the smallest x
of a dense test set with F(x) >= p) and as the limit of uniform quantiles
on (v - h, v) as h shrinks.

Second opinion: SciPy (`rv_discrete` with all probability at 0, shifted
by `loc = v`) returns -inf at all 27 grid levels for v = -inf.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the points are tagged pole (infinite quantile), so
   mpmath is not evaluated there; the route returns v, tested against the
   definition and the uniform limit (above). Every finite v on the grid is
   evaluated by mpmath at 50 and 100 digits (the same double).
3. **Second opinion**: SciPy, see "Expected".
4. **Off-grid**: 2,000 random (v, p) (Python `random.Random(20261235)`):
   v = -inf (10%), +inf (10%), or a finite v (uniform in [-10, 10], +-10^u
   with u uniform in [-323, 308.25], random bit patterns, whole numbers,
   and +-0, the smallest subnormal and the largest double); p uniform
   (40%), 10^-u with u in [0, 323] (20%), 1 - 10^-u with u in [0, 16]
   (20%), 0 or 1 (5%), or 1/2 + w 10^-u with w in [-1, 1] and u in [1, 17]
   (15%). Release build of a fresh project. statrs returns exactly v at all
   1,785 points with v != -inf or p in {0, 1} (211 with v = +inf, 100 with
   a subnormal or zero v). At all 215 points with v = -inf and 0 < p < 1
   it loops: statrs itself gave no result within 2 s at the 50 of them run
   directly (the others would only add looping threads), and a copy of the
   default method (below) with its bracketing loop capped at 1,000,000
   doublings hit the cap at all 215. Also 3,000 random (v, x)
   (`random.Random(20261234)`, the same v and x near v, its neighbouring
   doubles or random): `cdf` and `sf` are exact at every point (95 with an
   infinite v, 744 with x = v).
5. **Root cause** (from the source, `src/distribution/mod.rs`, the default
   `ContinuousCDF::inverse_cdf`): for 0 < p < 1 it brackets the root
   starting from `min()`; when that is not finite it starts at -2 and
   doubles `low` while `cdf(low) > p`. For v = -inf, `cdf` is 1 at every
   x (and at -inf itself, since -inf < -inf is false), so the doubling
   reaches -inf after 1,023 steps and then keeps adding -inf to itself
   forever. For v = +inf the matching loop on `high` stops, because
   `cdf(inf)` is 1. Confirmed with the copy above: with one line added
   (return `min()` when `min() == max()`, which a point mass meets) it
   returns -inf at all 215 random points and v at every other point, and
   every grid point passes.

## Fix

Part 126 (2026-12-26), part 11 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The new default quantile of finding 117 stops when its bracket reaches the end of the range, and -inf at both ends is the answer there. `Dirac` itself is unchanged. No signature changes.

- **On the data:** all 25 points of `dirac_ppf` pass, exactly.
- **Speed:** see finding 117. The fix is a by-product: whether infinite values count as extreme (question 27; they don't) does not depend on it.
