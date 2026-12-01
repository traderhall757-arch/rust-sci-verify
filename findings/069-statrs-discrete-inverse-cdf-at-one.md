# 069: statrs Poisson and Geometric inverse_cdf(1) return a finite count (u64::MAX, or 0) where the quantile is +inf

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Poisson`,
  through the default `DiscreteCDF::inverse_cdf`, and
  `statrs::distribution::Geometric`, through its own `inverse_cdf`)
- **Severity:** high (silently wrong answers: an ordinary finite count,
  18446744073709551615, where no finite count is the answer; for a Poisson
  rate below about 5.55e-17 the answer is 0)
- **Status:** approved (Claude, checklist complete, 2026-12-01)
- **Affected inputs:** every point at level 1 with an unbounded support: the
  20 points with p = 1 of `reference/data/poisson_ppf.jsonl` (one per rate)
  and the 15 points with q = 1 and p < 1 of `reference/data/geom_ppf.jsonl`.
  The exact lists are `POISSON_PPF_AT_ONE` and `GEOM_PPF_AT_ONE` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). The points are
  tagged `pole` by rule (the quantile is +inf), and a finite value at a pole
  is crate wrong (`docs/conventions.md`; the owner confirmed on 2026-12-01
  that a finite quantile where the true answer is +inf is crate wrong, not a
  convention). Two outcomes:
  1. **`u64::MAX`** at 18 Poisson rates (1e-10 to 1e8) and at all 15
     Geometric p < 1. `u64::MAX` is the type's largest value, which statrs
     uses as a stand-in for infinity (`max()`), but the caller receives a
     normal count.
  2. **0** at the Poisson rates 1e-300 and 1e-100 (off the grid: every rate
     up to 5.551115123125795e-17, just above 2^-54). That is the smallest
     count, the opposite of the right answer.

`Binomial` is not affected: its support ends at n, and `inverse_cdf(1) = n`
is right. A level of exactly 0 is right everywhere (finding 066 and the
datasets' q = 0 points).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{DiscreteCDF, Geometric, Poisson};

fn main() {
    // The true quantile at level 1 is +inf for each of these.
    println!("{:?}", Poisson::new(3.0).unwrap().inverse_cdf(1.0));
    println!("{:?}", Poisson::new(1e-100).unwrap().inverse_cdf(1.0));
    println!("{:?}", Geometric::new(0.5).unwrap().inverse_cdf(1.0));
    println!("{:?}", Geometric::new(1e-10).unwrap().inverse_cdf(1.0));
}
```

This is the program that was run (release and debug mode give the same
output). It gives the "Crate" column below.

## Expected

| Distribution | Parameter | Level | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|---|
| Poisson | lambda = 3 | 1 | 18446744073709551615 | +inf (no finite k) | inf |
| Poisson | lambda = 1e-100 | 1 | 0 | +inf (no finite k) | inf |
| Geometric | p = 0.5 | 1 | 18446744073709551615 | +inf (no finite k) | inf |
| Geometric | p = 1e-10 | 1 | 18446744073709551615 | +inf (no finite k) | inf |

The quantile at level q is the smallest k with F(k) >= q. For p < 1 the
geometric cdf is 1 - (1 - p)^k < 1 at every finite k, and the Poisson cdf
is 1 - P(X > k) < 1 because every term e^(-lambda) lambda^j / j! of the
upper tail is positive. So no finite k reaches 1 and the quantile is +inf.
mpmath is not evaluated at these points (the generator records NaN at a
`pole`); the tagging rules `_poisson_ppf_tags` and `_geom_ppf_tags` in
`reference/rsv_reference/functions.py` and their tests in
`reference/tests/test_functions.py` (`test_poisson_ppf_at_one_is_a_tagged_pole`,
`test_geom_poles_are_tagged_by_rule`) put the pole exactly at level 1 with
an unbounded support (not at p = 1 for Geometric, where all the mass is at
1 and the quantile is 1).

Second opinion: SciPy (`scipy.stats.poisson.ppf`, `scipy.stats.geom.ppf`)
returns inf at all 35 points.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: there is no mpmath value to compare (the true value
   is +inf); the tagging rule is tested as above, and the identity it rests
   on (the cdf of an unbounded discrete distribution with every pmf term
   positive stays below 1) is stated under "Expected".
3. **Second opinion**: SciPy, see "Expected".
4. **Off-grid**: 1,000 random Poisson rates lambda = 10^(-300 + 308 u) and
   1,000 random Geometric p (10^(-300 u) for 80%, 1 - 10^(-15 u) for the
   rest), u from a xorshift generator seeded with 20261217. Poisson returns
   `u64::MAX` at 81 rates (all from 1.38e-16) and 0 at 919 (all up to
   2.42e-17); a bisection on the rate puts the change between
   5.551115123125795e-17 (last 0) and 5.551115123125796e-17 (first
   `u64::MAX`), where e^(-lambda) first rounds to a double below 1.
   Geometric returns `u64::MAX` at every p < 1. No call returned a third
   value.
5. **Root cause** (from the source):
   - **Poisson** has no `inverse_cdf` of its own; the default
     `DiscreteCDF::inverse_cdf` (`src/distribution/mod.rs`) starts with
     `if p <= self.cdf(self.min()) { return self.min(); } else if p ==
     T::one() { return self.max(); }`, and `Poisson::max()` is `u64::MAX`.
     For lambda <= about 5.55e-17, `cdf(0) = e^(-lambda)` rounds to exactly
     1, so the first test already holds at p = 1 and 0 is returned.
   - **Geometric** (`src/distribution/geometric.rs`) returns `self.max()`
     at x = 1 by design (its comment: "iCDF(1) = +∞; saturate to supremum
     of u64 domain").
   A u64 cannot hold +inf, so a correct method has to say so another way:
   an error or `Option` at level 1, or a documented `u64::MAX` that callers
   must check for. Returning 0 for tiny rates is wrong under any reading;
   testing `p == 1` before the minimum would at least make it consistent.

## Notes

A level of exactly 1 comes up when a caller asks for the end of a 100%
interval, or maps a probability computed as 1 - (something that underflowed)
to a count. With `u64::MAX` back, `k + 1` overflows (a panic in debug builds)
and `k as f64` is 1.8e19, a plausible-looking number; with 0 back (tiny
rates) the "upper end" is below every other quantile. The count is wrong
only at level exactly 1; every level below 1 that a double can hold has a
finite quantile, which findings 066 and 068 cover. Other statrs discrete
distributions with an unbounded support (for example `NegativeBinomial`) are
checked in their own parts.
