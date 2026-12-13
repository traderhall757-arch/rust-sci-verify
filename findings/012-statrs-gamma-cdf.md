# 012: statrs Gamma and ChiSquared cdf and sf lose digits for large shape

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Gamma` and
  `statrs::distribution::ChiSquared`, methods `cdf` and `sf` of
  `ContinuousCDF`; both call `statrs::function::gamma::gamma_lr` /
  `gamma_ur`; `statrs::distribution::Erlang` calls `Gamma`'s, and
  `statrs::distribution::InverseGamma` calls them at 1/x,
  `statrs::distribution::Chi` at x^2/2, and `statrs::distribution::Poisson`
  at shape k + 1, x = lambda)
- **Severity:** low (an accuracy loss: up to 1.2e-9 on the grid and
  3.4e-9 off it, about 9 correct digits), plus subnormal results
  flushed to 0
- **Status:** approved (Claude, checklist complete, 2026-10-14). Fixed in `crates/statrs-fix` by
  patch 0002 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch))
  (Milestone 7, part 74, 2026-12-13; section "Fix"). Not submitted:
  nothing goes upstream without the owner's approval.
- **Affected inputs:** 25 of 538 points of `reference/data/gamma_cdf.jsonl`
  and 22 of 538 points of `reference/data/gamma_sf.jsonl` (tolerance 5e-13,
  the `gammainc` tolerance, since the owner tightened it on 2026-12-11;
  1e-12 before, when 22 and 21 points failed); the exact lists are `GAMMA_CDF` and `GAMMA_SF`
  in `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Only rate 1 is
  checked. `ChiSquared::new(k)` is `Gamma::new(k / 2, 0.5)` and multiplies x
  by 0.5 exactly, so `ChiSquared` with df = 2a at 2x fails at exactly the
  same points with the same values (checked on both datasets). `Erlang`
  (whole-number shape) calls `Gamma`'s `cdf` and `sf` directly; every point
  of both lists has a whole-number shape, so `Erlang` fails at all of them
  (checked on the 409 whole-number-shape points of each dataset, added
  2026-10-15). `InverseGamma::cdf` is `gamma_ur(a, 1/x)` and `sf` is
  `gamma_lr(a, 1/x)`, so it fails at 9 of 531 points of
  `reference/data/invgamma_cdf.jsonl` and 13 of 531 of
  `reference/data/invgamma_sf.jsonl` (tolerance 5e-13 since 2026-12-11,
  Milestone 6 part 65; 8 and 10 at 1e-12 before) for the same two causes (lists
  `INVGAMMA_CDF` and `INVGAMMA_SF`; added 2026-10-15): 20 points with
  a >= 1000 (4 of them, all at a = 1000 with errors 5.5e-13 to 9.9e-13,
  added by the tightening), worst 2.5e-11, and the subnormal results at a = 5, x = 1/750
  (`cdf`, true 2.5e-316) and a = 50, x = 1/1e-5 (`sf`, true 3.3e-315). Rounding
  1/x costs at most 3.4e-13 on that grid (its tolerance reason). Its
  panics for tiny x are finding 024. `Chi::cdf` is `gamma_lr(k/2, x^2/2)` and
  `sf` is `gamma_ur(k/2, x^2/2)`, so it fails at 6 of 514 points of
  `reference/data/chi_cdf.jsonl` and 7 of 514 of
  `reference/data/chi_sf.jsonl` for the same two causes (lists `CHI_CDF` and
  `CHI_SF`; added 2026-10-16): 9 points at k = 1e4 (shape 5e3), worst
  8.6e-12, and subnormal results returned as 0 (`cdf` at k = 100, true
  3.3e-315; `sf` at k = 10, 160 and 161, true 2.5e-316 to 2.2e-314).
  Rounding x * x costs at most 2.4e-13 on that grid (its tolerance reason);
  in finding 035's scan the errors start at k = 1454. Its panics where
  x * x under- or overflows are finding 035. `Poisson::cdf` at count k is
  `gamma_ur(k + 1, lambda)` and `sf` is `gamma_lr(k + 1, lambda)` (DLMF
  8.4.10), so it fails at 27 of 525 points of
  `reference/data/poisson_cdf.jsonl` and 30 of 525 of
  `reference/data/poisson_sf.jsonl` (tolerance 5e-13 since 2026-12-11,
  Milestone 6 part 65; 24 and 28 at 1e-12 before) for the same two causes
  (lists `POISSON_CDF` and `POISSON_SF`; added 2026-12-01): 56 points with
  lambda >= 500, 51 of them with k + 1 >= 1171 and 5 added by the tightening
  (lambda = 500, k = 477 and 723; lambda = 1000, k = 1948; lambda = 1e4,
  k = 9700 and 9900; errors 6.1e-13 to 8.8e-13; SciPy is 8.8e-13 off at
  lambda = 1000, k = 1948 too, so that point is "both wrong"), worst 3.0e-7 (`cdf`) and 3.4e-7 (`sf`) at
  lambda = 1e8, and `sf` at lambda = 1, k = 171 (true 1.7e-312, returned as
  0). lambda and k + 1 are exact there, so no input rounding is involved. A
  scan of 2,000 random points (Python `random.Random(20261210)`;
  lambda = 10^u with u uniform in [-3, 7], k as in finding 065's scan;
  reference by the dataset's route at 50 digits) fails 183 `cdf` points (178
  with k + 1 >= 1016, 5 subnormal results returned as 0) and 213 `sf` points
  (211 with k + 1 >= 1193, 2 subnormal), worst 1.8e-8 at a normal result,
  and nothing else. The Poisson quantile inherits cause 2 in its lower tail
  ([finding 066](066-statrs-poisson-inverse-cdf.md)). Called directly (added 2026-10-15),
  `statrs::function::gamma::gamma_lr` fails at 3 of 192 points of
  `reference/data/gammainc.jsonl` (a = 200, x = 2: true 2.8e-316, returned
  as 0; and, since the tightening, cause 1 at a = 1000, x = 500 and 1000;
  list `GAMMA_LR`; its panics at x = 0 are finding 032) and at 14 of
  51 points of `reference/data/gammainc_large.jsonl` (7 each at a = 1e8
  and 1e9, across the bulk and both tails down to 2e-198; list
  `GAMMA_LR_LARGE`). There cause 1 reaches 2.6e-7 (a = 1e8) and 4.1e-6
  (a = 1e9): the spacing of doubles near a ln a (1.8e9 and 2.1e10) is 2.4e-7
  and 3.8e-6, the absolute error that rounding the terms of `ax` leaves.
  Two groups,
  by cause (section "Root cause"):
  1. **Large shape** (45 points, all with a >= 1000; 4 of them, at a = 1000
     with errors 5.6e-13 to 9.9e-13, added by the tightening): the error grows like
     the shape, worst per shape 1.4e-12 (a = 1000), 2.4e-11 (1e4), 4.3e-10
     (1e5) and 1.2e-9 (1e6), across the bulk and both tails.
  2. **Subnormal results flushed to 0** (2 points): `cdf` at a = 50,
     x = 1e-5 (true 3.3e-315) and `sf` at a = 5, x = 750 (true 2.5e-316).
     Every result below about 1e-308 is returned as 0 (or its complement 1).

The quantile `inverse_cdf` has separate, more severe problems:
[finding 013](013-statrs-gamma-inverse-cdf.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{ChiSquared, ContinuousCDF, Gamma};

fn main() {
    let g = |a| Gamma::new(a, 1.0).unwrap();
    println!("{:?}", g(1e6).cdf(997000.0)); // should be 0.0013381041673135997
    println!("{:?}", g(1e6).sf(1e6)); // should be 0.4998670192391274
    println!("{:?}", g(1e5).cdf(1e5)); // should be 0.5004205221103651
    println!("{:?}", g(1e4).cdf(9000.0)); // should be 2.073299202433928e-25
    println!("{:?}", g(1e4).sf(13000.0)); // should be 4.712347177485643e-166
    println!("{:?}", g(1e3).cdf(905.1316701949486)); // should be 0.0010012389950642836
    println!("{:?}", g(50.0).cdf(1e-5)); // 0, should be 3.28791718e-315
    println!("{:?}", g(5.0).sf(750.0)); // 0, should be 2.52052905e-316
    // ChiSquared(k) is Gamma(k/2, rate 1/2): the same numbers.
    println!("{:?}", ChiSquared::new(2e6).unwrap().cdf(1994000.0)); // should be 0.0013381041673135997
}
```

This is the program that was run (release mode); it gives the "Crate"
column below.

## Expected

| a | x | Method | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|
| 1e6 | 997000 | `cdf` | 0.001338104168893909 | 0.0013381041673135997 | 0.0013381041673135986 | 1.2e-9 |
| 1e6 | 1e6 | `sf` | 0.4998670195812436 | 0.4998670192391274 | 0.4998670192391274 | 6.8e-10 |
| 1e5 | 1e5 | `cdf` | 0.5004205220662236 | 0.5004205221103651 | 0.5004205221103651 | 8.8e-11 |
| 1e4 | 9000 | `cdf` | 2.0732992024016744e-25 | 2.073299202433928e-25 | 2.0732992024338907e-25 | 1.6e-11 |
| 1e4 | 13000 | `sf` | 4.7123471773705207e-166 | 4.712347177485643e-166 | 4.7123471774867427e-166 | 2.4e-11 |
| 1000 | 905.1316701949486 | `cdf` | 0.0010012389950632714 | 0.0010012389950642836 | 0.0010012389950642825 | 1.0e-12 |
| 50 | 1e-5 | `cdf` | 0.0 | 3.28791718e-315 | 0.0 | 1.5e-7 |
| 5 | 750 | `sf` | 0.0 | 2.52052905e-316 | 0.0 | 1.1e-8 |

(x = 905.1316701949486 is a - 3 sqrt(a) for a = 1000. Errors of subnormal
results are relative to 2.2e-308, per `docs/conventions.md`.)

Second opinion: SciPy (`scipy.stats.gamma`) agrees with mpmath within
2.3e-13 at every row except the two subnormal ones, where it returns 0 as
well. There, and at every integer shape, the finite sum
Q(a, x) = e^-x sum_(k<a) x^k / k! (DLMF 8.4.10) is a second route; it is
tested against the dataset's route at a = 5, x = 750 and up to a = 1e6
(`reference/tests/test_functions.py`). For a = 50, x = 1e-5 the first two terms
of the series, x^50 e^-x / 50! (1 + x / 51) = 3.28791718e-315, already give
the double.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, built in release mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits to
   round to the same double. `mpmath.gammainc` does not converge for
   a = 1e6 near the mean, so the dataset uses the positive-term series
   DLMF 8.7.1 for x < a + 1 and Legendre's continued fraction DLMF 8.9.2
   above, with 60 extra bits. Both are tested against `mpmath.gammainc` (up
   to a = 1000), the finite sum DLMF 8.4.10 (integer a up to 1e6), the
   closed forms for a = 1/2 (erf, erfc) and a = 1 (exp), and P + Q = 1, in
   `reference/tests/test_functions.py`.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 20,000 random points (Python `random.Random(20261014)`):
   a = 10^u with u uniform in [-2, 6]; x = a + z sqrt(a) with z uniform in
   [-40, 40] (60%; where that is not positive, x = a 10^v with v uniform in
   [-30, 0]) or x = a 10^v with v uniform in [-30, 4] (40%); reference by
   the dataset's route at 30 digits. `cdf` fails 1,780 (8.9%) and `sf`
   2,009 (10.0%). Of these, 1,725 and 1,995 have a normal true value, all
   with a >= 754; worst per decade of a: 1.6e-12 (a from 100 to 1000),
   2.1e-11, 2.4e-10 and 3.4e-9 (1e5 to 1e6). The other 55 and 14 are
   subnormal results returned as 0. All 3,789 pass with the two fixes
   below (worst error left 1.4e-13), so every failure has one of the causes
   below.
5. **Root cause** (confirmed by experiment): `gamma_lr` and `gamma_ur`
   (`src/function/gamma.rs`) are the Cephes-style series and continued
   fraction, scaled by `exp(ax)` with
   `ax = a * x.ln() - x - ln_gamma(a)`. A copy of both functions (scratch,
   not committed; it reproduces statrs bit for bit on all 1,044 grid
   evaluations with x > 0) with switchable fixes shows:
   - **Cause 1:** for large a the three terms of `ax` are each about
     a ln a (1.3e7 at a = 1e6) while their sum is small (about
     -(x - a)^2 / (2a) - ln(2 pi a) / 2). Each term is rounded to a double
     whose spacing is 1.9e-9 at 1.3e7, so `ax` carries an absolute error of
     that size, and `exp(ax)` turns it into the same relative error in P.
     statrs's `ln_gamma` is not the problem: it is within about one ulp of
     ln Gamma(a) for a = 1e3 to 1e6 (measured). Supplying the correctly
     rounded `ax` (from mpmath) to the copy brings every one of the 41
     points within 2.8e-13. A method that forms x - a exactly and expands
     in (x - a) / a (Temme's uniform expansion, DLMF 8.12, used by Boost
     and SciPy for large a) avoids the cancellation.
   - **Cause 2:** both functions return exactly 0 or 1 when
     `ax < -709.78` (where `exp(ax)` would be below the smallest normal
     double), although the result `exp(ax) * sum / a` is still a subnormal
     number. Scaling in log space instead, `exp(ax + ln(sum / a))`, gives
     both subnormal points exactly.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 13 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Poisson` | `inverse_cdf(cdf(x))` round trip | 11 | `PROPERTIES_POISSON` |
| `Poisson` | the cdf equals the running sum of the pmf | 2 (1 added by the 5e-13 tightening: lambda = 1e4, k = 9000, where `cdf` fails) | `PROPERTIES_POISSON` |

## Fix

Milestone 7, part 74 (2026-12-13): patch 0002 (in git history at `07120f4`; since part 79 part of [the combined patch](../fixes/statrs/0001-Fix-erfc-incomplete-gamma-and-beta-quantiles-and-the.patch))
rewrites `gamma_lr` and `gamma_ur` with the method of the puruspe fix
(Milestone 5, part 58): the prefactor x^a e^-x / Gamma(a) is
R(a) exp(-a g((x - a) / a)) with g(t) = t - ln(1 + t) evaluated without
cancellation (DiDonato and Morris, ACM TOMS 12 (1986) 377-393), Temme's
uniform expansion (DLMF 8.12.3-8.12.10) gives the smaller tail for a >= 20
and |x - a| <= 0.4 a, and elsewhere the series DLMF 8.7.1 or the continued
fraction DLMF 8.9.2 gives the smaller tail. This removes both causes:
nothing is formed as exp(a ln x - x - ln Gamma(a)), and results below
1e-308 are computed, not flushed. Verified in `crates/statrs-fix` (a
verbatim copy of the patched code, with `Gamma`, `ChiSquared`, `Erlang`,
`InverseGamma`, `Chi` and `Poisson` cdf and sf copied because they call
it; [reports/statrs-fix-0.1.0.md](../reports/statrs-fix-0.1.0.md)): no
point of `gammainc`, `gammainc_large`, `gamma_cdf`, `gamma_sf`,
`invgamma_cdf`, `invgamma_sf`, `chi_sf`, `poisson_cdf` or `poisson_sf` is
crate wrong, and `chi_cdf` fails only at 3 points of finding 035. All 156
points of this finding are cleared (`GAMMA_LR` 3, `GAMMA_LR_LARGE` 14,
`GAMMA_CDF` 25, `GAMMA_SF` 22, `INVGAMMA_CDF` 9, `INVGAMMA_SF` 13,
`CHI_CDF` 6, `CHI_SF` 7, `POISSON_CDF` 27, `POISSON_SF` 30; `ChiSquared`
and `Erlang` pass on the same 47 `Gamma` points). Worst relative errors:
`gamma_lr` 7.7e-14, `gamma_ur` and the `Gamma`, `ChiSquared` and `Erlang`
cdf and sf 1.6e-13, `InverseGamma` 2.7e-13 (rounding 1/x alone costs up to
3.4e-13), `Chi` below 2e-13, `Poisson` 1.2e-13; CI asserts each stays below
the bound in `crates/check-statrs-fix/src/verify.rs`. The 13 Poisson points
of the property checks were not rerun on the fix in this part (the property
checks run on statrs only).

The property checks were rerun once with statrs patched by 0001 to 0005
(Milestone 7, part 77, 2026-12-13; `check-statrs` with a local
`[patch.crates-io]`, not committed). Of the 13 property points of this
finding, the 11 `Poisson` round trips pass. The 2 running-sum points
(lambda = 1e4, k = 7000 and 9000) still fail, but now only through the
pmf (finding 065): the patched cdf is within 5e-14 of mpmath there, and
the sum of statrs's pmf is 3e-12 off. No new property point fails through
this finding.

## Notes

`gamma_lr` and `gamma_ur` are also public (`statrs::function::gamma`), so
direct callers get the same errors; this project checks them only through
the distributions. Severity is low: the largest error is about 1e-9, and the
flushed values are below 1e-308. The gamma quantile (finding 013) inherits
both causes.
