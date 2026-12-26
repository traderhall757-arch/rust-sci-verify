# 078: statrs Categorical inverse_cdf panics at q = 0 and q = 1 and wherever the weights add up past the largest double, and compares q with a rounded cdf in the upper tail

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Categorical`,
  method `inverse_cdf` of `DiscreteCDF`, which `Categorical` overrides)
- **Severity:** high (silently wrong answers: 0 instead of 1 at
  w = (1, 1.000000085e-10), q = 1 - 1e-10, and off the grid a category with
  weight 0), plus panics
- **Status:** approved (Claude, checklist complete, 2026-12-05). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 93 of 625 points of `reference/data/categorical_ppf.jsonl`
  (tolerance 0). The exact list is `CATEGORICAL_PPF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Three causes:
  1. **q = 0 and q = 1 panic** for every weight vector (48 points, 2 for
     each of the 24 vectors): `inverse_cdf` starts with
     `if x >= 1.0 || x <= 0.0 { panic!("x must be in [0, 1]") }`. The
     quantile is defined there: the smallest k with F(k) >= q is 0 at
     q = 0 and the last category with a positive weight at q = 1 (3 for
     (1, 2, 3, 4), 1 for (1, 1, 0, 0)). statrs documents the panic, and its
     message names the closed interval it refuses; the default
     `inverse_cdf` of the other discrete distributions returns `min()` and
     `max()` there.
  2. **The sum of the weights overflows** (44 points: every other grid q
     on (1e308, 1e308) and (M, 1, M), M the largest double, 22 each).
     The stored cdf is then 0 and NaN (finding 077), and the binary search
     compares q with NaN through `partial_cmp(..).unwrap()`, which panics
     ("called `Option::unwrap()` on a `None` value"), at every q.
  3. **q is compared with the rounded cdf in the upper tail** (1 point):
     at w = (1, 1.000000085e-10), q = 1 - 1e-10 (the double nearest), the
     tail S(0) = 1.0000000849e-10 is above 1 - q = 1.000000082740371e-10
     by 2.2e-9 of itself (beyond the grid's 1e-9 margin), so F(0) < q and
     the quantile is 1; but F(0) and q are less than an ulp of 1 apart and
     the stored F(0) = 1 / (1 + 1.000000085e-10) rounds to q exactly, so
     statrs returns 0. Off the grid this gives answers off by up to 5
     categories (checklist).

  Every other point passes. Off the grid, a fourth cause: where q equals a
  value of the cdf exactly and zero weights repeat that value,
  `binary_search_by` may return any of the equal entries, not the first:
  `inverse_cdf(0.5)` is 2 for w = (1, 0, 0, 1) (true 0), a category with
  probability 0. Such q lie on a step of the cdf, inside the grid's margin,
  so no grid point shows it.

The probability functions have failures of their own:
[finding 077](077-statrs-categorical.md).

## Reproduction

`cargo new repro && cd repro`, add `statrs = "=0.19.1"` to `[dependencies]`,
and put in `src/main.rs`:

```rust
//! Finding 078: statrs 0.19.1 Categorical inverse_cdf.
use statrs::distribution::{Categorical, DiscreteCDF};
use std::panic::catch_unwind;

fn show(label: &str, w: &'static [f64], q: f64) {
    let r = catch_unwind(|| Categorical::new(w).unwrap().inverse_cdf(q));
    match r {
        Ok(k) => println!("{label} {k}"),
        Err(_) => println!("{label} panic"),
    }
}

fn main() {
    std::panic::set_hook(Box::new(|info| eprintln!("  (panic: {info})")));
    show("A w = (1, 2, 3, 4),       q = 0          ->", &[1.0, 2.0, 3.0, 4.0], 0.0); // true 0
    show("B w = (1, 2, 3, 4),       q = 1          ->", &[1.0, 2.0, 3.0, 4.0], 1.0); // true 3
    show("C w = (1e308, 1e308),     q = 0.25       ->", &[1e308, 1e308], 0.25); // true 0
    show("D w = (1, 1.000000085e-10), q = 1 - 1e-10 ->", &[1.0, 1.000000085e-10], 0.9999999999); // true 1
    show("E w = (1, 0, 0, 1),       q = 0.5        ->", &[1.0, 0.0, 0.0, 1.0], 0.5); // true 0
}
```

Output (debug and release builds alike; the panic messages go to standard
error, shortened here):

```
  (panic: panicked at .../statrs-0.19.1/src/distribution/categorical.rs:196:13:
x must be in [0, 1])
A w = (1, 2, 3, 4),       q = 0          -> panic
  (panic: panicked at .../statrs-0.19.1/src/distribution/categorical.rs:196:13:
x must be in [0, 1])
B w = (1, 2, 3, 4),       q = 1          -> panic
  (panic: panicked at .../statrs-0.19.1/src/distribution/categorical.rs:123:53:
called `Option::unwrap()` on a `None` value)
C w = (1e308, 1e308),     q = 0.25       -> panic
D w = (1, 1.000000085e-10), q = 1 - 1e-10 -> 0
E w = (1, 0, 0, 1),       q = 0.5        -> 2
```

## Expected

| w, q | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1, 2, 3, 4), 0 | panic | 0 | -1 |
| (1, 2, 3, 4), 1 | panic | 3 | 3 |
| (1e308, 1e308), 0.25 | panic | 0 | NaN |
| (1, 1.000000085e-10), 1 - 1e-10 | 0 | 1 | 0 |
| (1, 0, 0, 1), 0.5 (off the grid) | 2 | 0 | 0 |

Second opinion: SciPy (`scipy.stats.rv_discrete` on the weights divided by
their double sum) agrees at q = 1 and on (1, 0, 0, 1); it returns -1 at
q = 0 (its convention for every discrete distribution), refuses weights
whose sum overflows (NaN) and compares q with a rounded cdf as statrs does.
So the table was checked with Python's exact `fractions`: every quantile is
the smallest k with (w_0 + ... + w_k) / sum(w) >= q in exact rationals. In
`reference/tests/test_functions.py` the generator's quantiles are tested at
every grid point against mpmath's floating cdf at 2200 bits (F(k - 1) < q <=
F(k), and the answer is a category with a positive weight), and the
(1, 1.000000085e-10) point is tested to lie beyond the margin while F(0)
rounds to q.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the quantile is computed in exact rationals (the
   value is a whole number, the same at 50 and 100 digits) and checked
   against mpmath's cdf as described under "Expected".
3. **Second opinion**: see "Expected".
4. **Off-grid**: 2,000 random (w, q) (Python `random.Random(20261233)`):
   weight vectors as in finding 077's scan; q = 0 (5%), 1 (5%), a value of
   the vector's cdf rounded to a double (25%; these lie on a step),
   10^-u with u uniform in [0, 300] (20%), 1 - 10^-u with u in [1, 15]
   (20%), or uniform in [0, 1) (25%). statrs's values come from a release
   build of a fresh project; the truth from the generator's route. Off a
   step, statrs fails 130 points at q = 0 and 336 at q = 1 (many cdf values
   picked are 1) with a panic, 12 with a panic where the sum of the weights
   overflows, and 16 in the upper tail (q > 1/2, off by 1 to 5 categories,
   e.g. 6 instead of 1 at (6.8e14, 6.8e6, 5.2e-305, 0, 0.0051, 1.0e-15,
   3.7e-7, 44.8), q = 1 - 6.6e-14). On a step (not judged on the grid) it
   returns a category with weight 0 at 6 points where q is exactly a cdf
   value. 4 more points have a subnormal q next to a subnormal cdf value
   (e.g. q = 8e-323 at (1.2e-14, 1.5e308), where F(0) = 7.9e-323): there
   a cdf rounded to a subnormal double cannot separate q from F(k), and the
   careful copy below is off as well; they are not part of this finding
   (see "Known problems" in `docs/status.md`).
5. **Root cause** (from the source, `src/distribution/categorical.rs`):
   `inverse_cdf` panics for `x <= 0.0` or `x >= 1.0`, then calls `locate`,
   which runs `binary_search_by(|v| v.partial_cmp(&x).unwrap())` on the
   stored cdf `cdf_sum / prob_sum` and returns the index found, `Ok(idx)`
   or `Err(idx)`. Confirmed with a copy that returns 0 at q = 0 and the
   last positive weight at q = 1, scales the weights by the largest one
   (finding 077), and returns the first k with cdf(k) >= q for q <= 1/2 and
   the first k with sf(k) <= 1 - q above (sf summed from the tail): it
   passes every grid point and every random point off a step but the 4
   subnormal ones, and returns the first category at every exact step.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 132 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Categorical` | `inverse_cdf(cdf(x))` round trip | 132 | `PROPERTIES_CATEGORICAL` |

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). Cause 1: 0 and 1 are accepted; the quantile at 1 is the last category with a positive weight. Cause 2 goes with finding [077](077-statrs-categorical.md). Cause 3: above 1/2 the search compares 1 - q with the stored upper sums. Cause 4 (zero weights): the search returns the first category that reaches q. Outside [0, 1] and for NaN it still panics. No signature changes.

- **On the data:** all 93 points pass.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it): none of 32,000 quantiles is wrong; the release is wrong or panics at 12,937.
- **Speed:** 5 ns instead of 5.5 for 4 categories, 17 instead of 14 for 1,000.
- **Changed in kind:** a level of exactly 0 or 1 gives a category, where it was a documented panic; two of statrs's tests expected that and ask for -0.1 and 1.1 now.
