# 069: statrs Poisson, Geometric and NegativeBinomial inverse_cdf(1) return a finite count (u64::MAX, or 0) where the quantile is +inf

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Poisson` and,
  since 2026-12-01 (part 45), `statrs::distribution::NegativeBinomial`,
  through the default `DiscreteCDF::inverse_cdf`, and
  `statrs::distribution::Geometric`, through its own `inverse_cdf`)
- **Severity:** high (silently wrong answers: an ordinary finite count,
  18446744073709551615, where no finite count is the answer; for a Poisson
  rate below about 5.55e-17 the answer is 0)
- **Status:** approved (Claude, checklist complete, 2026-12-01). `crates/statrs-fix` has a second function that reports the error, `try_inverse_cdf`, from [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"); `inverse_cdf` keeps its answer. Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** every point at level 1 with an unbounded support: the
  20 points with p = 1 of `reference/data/poisson_ppf.jsonl` (one per rate)
  the 15 points with q = 1 and p < 1 of `reference/data/geom_ppf.jsonl`
  and the 42 points with q = 1 and p < 1 of
  `reference/data/nbinom_ppf.jsonl` (section "NegativeBinomial"). The exact
  lists are `POISSON_PPF_AT_ONE`, `GEOM_PPF_AT_ONE` and `NBINOM_PPF_AT_ONE` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). The points are
  tagged `pole` by rule (the quantile is +inf), and a finite value at a pole
  is crate wrong (`docs/conventions.md`; the owner confirmed on 2026-12-01
  that a finite quantile where the true answer is +inf is crate wrong, not a
  convention). Two outcomes:
  1. **`u64::MAX`** at 18 Poisson rates (1e-10 to 1e8), at all 15
     Geometric p < 1 and at all 42 NegativeBinomial points. `u64::MAX` is the type's largest value, which statrs
     uses as a stand-in for infinity (`max()`), but the caller receives a
     normal count.
  2. **0** at the Poisson rates 1e-300 and 1e-100 (off the grid: every rate
     up to 5.551115123125795e-17, just above 2^-54). That is the smallest
     count, the opposite of the right answer. NegativeBinomial does the
     same off the grid, for p within 1e-15 of 1 and wherever p^r rounds to
     1.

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

## NegativeBinomial (added 2026-12-01)

`NegativeBinomial::inverse_cdf` is the default `DiscreteCDF::inverse_cdf`,
like Poisson's, and `NegativeBinomial::max()` is `u64::MAX`. At q = 1 it
returns `u64::MAX` at all 42 grid points with p < 1 (6 values of r from
0.01 to 1e5 times 7 values of p from 1e-10 to 1 - 1e-10; list
`NBINOM_PPF_AT_ONE`). For p < 1 every pmf term
Gamma(r + k) / (Gamma(r) k!) p^r (1 - p)^k is positive, so the cdf stays
below 1 at every finite k and the quantile is +inf; the tagging rule
`_nbinom_ppf_tags` and its test `test_nbinom_poles_are_tagged_by_rule` put
the pole exactly there (not at p = 1, where all the mass is at 0, the
quantile is 0, and statrs returns 0). SciPy (`scipy.stats.nbinom.ppf`)
returns inf at all 42.

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{DiscreteCDF, NegativeBinomial};

fn main() {
    // The true quantile at level 1 is +inf for each of these (p < 1).
    let nb = |r: f64, p: f64| NegativeBinomial::new(r, p).unwrap();
    println!("{:?}", nb(10.0, 0.5).inverse_cdf(1.0));
    println!("{:?}", nb(0.01, 1e-10).inverse_cdf(1.0));
    println!("{:?}", nb(1e6, 0.9999999999999999).inverse_cdf(1.0));
    println!("{:?}", nb(0.001, 0.99999999999999).inverse_cdf(1.0));
}
```

This is the program that was run (release and debug mode give the same
output): 18446744073709551615 twice, then 0 twice (the last two are off the
grid).

| r | p | Crate | mpmath (true value) | SciPy |
|---|---|---|---|---|
| 10 | 0.5 | 18446744073709551615 | +inf | inf |
| 0.01 | 1e-10 | 18446744073709551615 | +inf | inf |
| 1e6 | 0.9999999999999999 | 0 | +inf | inf |
| 0.001 | 0.99999999999999 | 0 | +inf | inf |

### Checklist for the NegativeBinomial points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: no mpmath value is needed (+inf); the tagging rule
   is tested as above, and the identity it rests on is stated above.
3. **Second opinion**: SciPy, see above.
4. **Off-grid**: 1,000 random points (Python `random.Random(20261220)`):
   r = 10^u with u uniform in [-4, 8]; p = 10^v with v uniform in [-300, 0]
   for 60% of them and 1 - 10^w with w uniform in [-15.9, -0.3] for the
   rest. 962 return `u64::MAX` and 38 return 0: 24 with p within 1e-15 of
   1 and 14 where p^r is exactly 1 as a double (tiny r with p next to 1,
   for example r = 0.001, p = 1 - 1e-14). None returns anything else.
5. **Root cause**: as for Poisson, the default search returns the minimum 0
   when q <= cdf(0), and only after that tests q == 1. `cdf(0)` is
   `beta_reg(r, 1, p)`, which is exactly 1 when p is within 1e-15 of 1
   (finding 019) and when p^r rounds to 1; then 0 is returned at q = 1.
   Otherwise `max()`, `u64::MAX`, is returned.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 757 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Geometric` | `inverse_cdf(cdf(x))` round trip | 189 | `PROPERTIES_GEOMETRIC` |
| `NegativeBinomial` | `inverse_cdf(cdf(x))` round trip | 276 | `PROPERTIES_NEGATIVE_BINOMIAL` |
| `Poisson` | `inverse_cdf(cdf(x))` round trip | 292 | `PROPERTIES_POISSON` |

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). By the owner's rule for faults that need another signature (question 16, 2026-12-24), a second function is added and the old one stays as it is.

- **`DiscreteCDF::try_inverse_cdf(p)`** returns the quantile, or an error: `InverseCdfError::ArgumentOutOfRange` for a p that is no probability, and the new `InverseCdfError::QuantileOutOfRange` where no number of the type is the answer. That is the case at p = 1 for a distribution without a largest value, and below 1 where the quantile is above 2^64 (`Geometric` with p = 1e-19 at 0.9, where `inverse_cdf` panics; `Poisson` with a rate of 1e30, where it returns `u64::MAX`). `ContinuousCDF` has a method of the same name and error type. It is a provided method on a trait, and the enum is `#[non_exhaustive]`, so no caller and no implementor breaks.
- **`inverse_cdf` is unchanged at 1:** its 20 `Poisson`, 15 `Geometric` and 42 `NegativeBinomial` points stay failures, in the lists `POISSON_PPF_AT_ONE`, `GEOM_PPF_AT_ONE` and `NBINOM_PPF_AT_ONE` of `crates/check-statrs-fix/src/expected.rs`.
- **On the data:** `try_inverse_cdf` gives the error at all 77 of these points (an error at a pole is an accepted answer, `docs/conventions.md`) and the right quantile at every other point, except the 10 `Poisson` and `NegativeBinomial` points at 5e-324 of finding 066.
- **Where one count holds everything** (`NegativeBinomial` with p = 1 or r = 0, `Geometric` with p = 1), the quantile at 1 is that count, not an error.

## Notes

A level of exactly 1 comes up when a caller asks for the end of a 100%
interval, or maps a probability computed as 1 - (something that underflowed)
to a count. With `u64::MAX` back, `k + 1` overflows (a panic in debug builds)
and `k as f64` is 1.8e19, a plausible-looking number; with 0 back (tiny
rates) the "upper end" is below every other quantile. The count is wrong
only at level exactly 1; every level below 1 that a double can hold has a
finite quantile, which findings 066 and 068 cover. Other statrs discrete
distributions with an unbounded support are checked in their own parts;
`NegativeBinomial` (part 45) has the same problem, section
"NegativeBinomial".
