# 019: statrs Beta cdf returns exactly 1 within 1e-15 of x = 1, and cdf and sf lose digits for large shapes

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Beta`, methods
  `cdf` and `sf` of `ContinuousCDF`; both call
  `statrs::function::beta::beta_reg`)
- **Severity:** high (a silently wrong answer: `cdf` returns exactly 1 for
  0.917 at a = 1e4, b = 0.1, x = 1 - 1e-15, 9.1% off), plus an accuracy loss
  that grows with the larger shape: up to 5.0e-10 on the grid and 1.5e-9 off
  it; through `Binomial::cdf` and `sf` (n up to 1e8) also values that are
  not probabilities, -0.54 and 1.54 where 0.5 is right
- **Status:** approved (Claude, checklist complete, 2026-10-15)
- **Affected inputs:** 156 of 1895 points of `reference/data/beta_cdf.jsonl`
  and 129 of 1895 points of `reference/data/beta_sf.jsonl` (tolerance
  1e-12), and 92 and 134 of 1222 points of `binom_cdf.jsonl` and
  `binom_sf.jsonl` (section "Binomial cdf and sf"); the exact lists are
  `BETA_CDF`, `BETA_SF`, `BINOM_CDF` and `BINOM_SF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). Two groups, by
  cause (section "Root cause"):
  1. **Exactly 1 next to x = 1** (19 `cdf` points, none of `sf`): at
     x = 1 - 1e-15 (the double 0.999999999999999) `cdf` returns 1 for every
     a when b = 0.1 or 0.5, and for a = 1e4 when b = 1. The error is the
     true upper tail 1 - I: from 1.0e-11 (a = 1e4, b = 1) and 5.6e-9
     (a = 0.1, b = 0.5) up to 9.1e-2 (a = 1e4, b = 0.1). Every x within 1e-15
     of 1 gives exactly 1; that is wrong whenever the upper tail there is
     above about 1e-16, i.e. for b below about 1.
  2. **Large shapes** (137 `cdf` and all 129 `sf` points; every one has
     max(a, b) >= 100): errors from 1e-12 to 6e-11 across the bulk and both
     tails, growing with the larger shape (worst per value of max(a, b):
     9.9e-12 at 100, 2.8e-11 at 1000, 5.0e-10 at 1e4), largest where the
     result is formed as 1 minus the other tail: 3.2e-10 for
     `cdf(0.9998951379361433)` at a = 1e4, b = 0.1 and 5.0e-10 for its
     mirror image, `sf(0.00010486206385669913)` at a = 0.1, b = 1e4.

  `Beta::cdf` is `statrs::function::beta::beta_reg`, which is also public;
  called directly on the three betainc datasets (added 2026-10-15; tolerance
  1e-12, lists `BETA_REG`, `BETA_REG_LARGE`, `BETA_REG_SWITCH`) it fails 35
  of 639 points of `betainc.jsonl` (worst 5.7e-11), 98 of 144 of
  `betainc_large.jsonl` (a, b from 3001 to 1e5; worst 6.1e-7) and 62 of 186
  of `betainc_switch.jsonl` (worst 1.4e-8). A copy of `beta_reg` that is bit
  for bit equal to statrs on all 969 points shows the causes: with the
  correctly rounded prefactor (from mpmath) in place of the one formed from
  separately rounded logarithms, all but 1 point pass (cause 2); the last
  one, a = b = 1e5 at x = 0.5 (6.1e-7), also needs more than the 140
  continued-fraction steps statrs allows (the cap noted in finding 021).
  With both changes all 969 pass (worst 2.6e-13). The cut-off of cause 1
  does not occur on these grids.

`Binomial::cdf` and `Binomial::sf` (added 2026-12-01, part 43) are
`beta_reg` too and fail 92 and 134 of the 1222 points of `binom_cdf.jsonl`
and `binom_sf.jsonl` (lists `BINOM_CDF` and `BINOM_SF`). For them the
140-step cap is not harmless: at n = 1e8 near the mean `cdf` returns
-0.54 and `sf` 1.54 where both are about 0.5 (section "Binomial cdf and
sf"). Seven more `cdf` points fail because statrs rounds 1 - p before the
call; they are in [finding 067](067-statrs-binomial.md).

statrs's `StudentsT` uses the same `beta_reg` and shares both causes
([finding 010](010-statrs-students-t.md), causes 2 and 3), and so does
`FisherSnedecor`, which adds a rounded argument and, for shapes near 5e4,
suffers from the 140-iteration cap
([finding 021](021-statrs-fisher-snedecor-cdf.md)).
`Beta::inverse_cdf` has its own, worse problems:
[finding 020](020-statrs-beta-inverse-cdf.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Beta, ContinuousCDF};

fn main() {
    let beta = |a, b| Beta::new(a, b).unwrap();
    println!("{:?}", beta(1e4, 0.1).cdf(0.999999999999999)); // should be 0.9165122714031607
    println!("{:?}", beta(0.5, 0.5).cdf(0.999999999999999)); // should be 0.9999999798763621
    println!("{:?}", beta(79372.2, 0.106553).cdf(0.9999999999999997)); // should be 0.921339739174892
    println!("{:?}", beta(1e4, 1e4).cdf(0.5)); // should be 0.5
    println!("{:?}", beta(1e4, 1e4).cdf(0.46464554479100484)); // should be 6.739002403910842e-24
    println!("{:?}", beta(1.0, 1e4).cdf(1e-100)); // should be 1.0000000000000001e-96
    println!("{:?}", beta(1e4, 0.1).cdf(0.9998951379361433)); // should be 0.022330569703958216
    println!("{:?}", beta(0.1, 1e4).sf(0.00010486206385669913)); // should be 0.022330569703971435
    println!("{:?}", beta(71839.6, 0.131114).cdf(0.9999877675)); // should be 0.039496308017432535
}
```

This is the program that was run (release and debug mode give the same
output); it gives the "Crate" column below.

## Expected

| a | b | x | Method | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|---|
| 1e4 | 0.1 | 1 - 1e-15 | `cdf` | 1.0 | 0.9165122714031607 | 0.9165122714031606 | 9.1e-2 |
| 0.5 | 0.5 | 1 - 1e-15 | `cdf` | 1.0 | 0.9999999798763621 | 0.9999999787878232 | 2.0e-8 |
| 79372.2 | 0.106553 | 0.9999999999999997 | `cdf` | 1.0 | 0.921339739174892 | 0.9213397391748921 | 8.5e-2 |
| 1e4 | 1e4 | 0.5 | `cdf` | 0.5000000000286743 | 0.5 | 0.4999999999999989 | 5.7e-11 |
| 1e4 | 1e4 | 0.46464554479100484 | `cdf` | 6.739002403522573e-24 | 6.739002403910842e-24 | 6.739002403910101e-24 | 5.8e-11 |
| 1 | 1e4 | 1e-100 | `cdf` | 9.99999999975849e-97 | 1.0000000000000001e-96 | 1.0000000000000001e-96 | 2.4e-11 |
| 1e4 | 0.1 | 0.9998951379361433 | `cdf` | 0.02233056971103642 | 0.022330569703958216 | 0.02233056970395821 | 3.2e-10 |
| 0.1 | 1e4 | 0.00010486206385669913 | `sf` | 0.022330569715089843 | 0.022330569703971435 | 0.022330569703971435 | 5.0e-10 |
| 71839.6 | 0.131114 | 0.9999877675 | `cdf` | 0.03949630795747194 | 0.039496308017432535 | 0.03949630801743255 | 1.5e-9 |

Second opinion: SciPy (`scipy.stats.beta`) agrees with mpmath within
2.2e-15 at every row except two: 1.1e-13 at a = b = 1e4,
x = 0.46464554479100484 (within tolerance), and a = b = 0.5,
x = 1 - 1e-15, where SciPy is 1.1e-9 off itself. There the closed form I = (2/pi) asin(sqrt x) gives the
mpmath value (tested in `reference/tests/test_functions.py`, together with
the positive-term series DLMF 8.17.8 at the 3rd, 5th, 7th and 8th rows).

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits to
   round to the same double (one `beta_cdf` point, a = 1, b = 100,
   x = 1e-100, is an exact rounding tie and tagged `unstable-reference`).
   The route, the continued fraction DLMF 8.17.22 on whichever side of the
   switch point it converges with 1 - x exact (`_mp_beta_cdf`,
   `_mp_beta_sf`), is tested against `mpmath.betainc`, the positive-term
   series DLMF 8.17.8 in both tails, closed forms for a = b = 1/2, b = 1 and
   a = 1, and cdf + sf = 1, in `reference/tests/test_functions.py`.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 20,000 random points (Python `random.Random(20261015)`):
   a, b = 10^u with u uniform in [-1, 5]; x uniform in (0, 1) for half the
   points, x = 10^v with v uniform in [-300, 0] for a quarter, and
   x = 1 - 10^v with v uniform in [-16, 0] for the rest; each a, b and 10^v
   rounded to 6 significant digits; mpmath at 50 and 100 digits (they agreed
   at all 20,000). `cdf` fails 929 (4.6%), `sf` 910 (4.6%). Removing the
   cut-off (cause 1) fixes 45 `cdf` points, all with 1 - x <= 1e-15 and
   b < 0.98; the worst `cdf` error drops from 8.5e-2 to 1.5e-9. Every other
   failure has max(a, b) >= 10.3; worst per decade of max(a, b), `cdf`:
   2.7e-12 (10 to 100), 4.8e-12 (100 to 1000), 4.3e-11 (1000 to 1e4),
   1.5e-9 (1e4 to 1e5); `sf`: 1.6e-12, 2.4e-12, 4.0e-11, 2.7e-10.
5. **Root cause** (confirmed with a copy of `beta_reg` and of `Beta::cdf`
   and `Beta::sf`, scratch, not committed, that reproduces statrs bit for
   bit on all 1,732 interior grid points and the 20,000 random points and
   can switch the pieces below). `beta_reg` (`src/function/beta.rs`) is the
   Numerical Recipes continued fraction (at most 140 iterations) with the
   prefactor `bt = exp(ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) +
   a ln x + b ln(1 - x))`; for x >= (a + 1)/(a + b + 2) it returns
   `1 - bt * cf(b, a, 1 - x) / b`. `Beta::sf` computes
   `1 - beta_reg(a, b, x)` below that switch point and
   `beta_reg(b, a, 1 - x)` above it.
   - **Cause 1:** `beta_reg` sets `bt = 0` when x is within 1e-15 of 1
     (`ulps_eq!(x, 1.0, epsilon = MODULE_EPS)`, `MODULE_EPS = 1e-15`), so it
     returns 1 - 0 = 1. The neglected tail is
     I_(1-x)(b, a), about (1 - x)^b / (b B(a, b)), which for b < 1 is far
     from negligible: (1e-15)^0.1 = 0.03. `sf` is not affected (it calls
     `beta_reg(b, a, 1 - x)` there, where 1 - x is not near 1). Removing the
     cut-off removes all 19 grid points of group 1.
   - **Cause 2:** the prefactor's logarithms are rounded separately and
     then summed and exponentiated. They reach 1.78e5 on the grid
     (`ln_gamma(2e4)` at a = b = 1e4), so rounding alone can cost
     2.0e-11 (`reference/tests/test_functions.py` checks this number), and
     statrs's `ln_gamma` has its own error of about 1e-13 per call
     (finding 010). Using the correctly rounded prefactor (computed with
     mpmath) instead, with the cut-off also removed, leaves **no failures
     on the grid** (worst then 7.2e-13 for `cdf`, 7.9e-13 for `sf`) and
     8 of 20,000 off it (7 `cdf`, 1 `sf`, 1.1e-12 to 7.4e-12, all with
     a or b >= 15,576 and x within 1e-3 of 0 or 1: the continued
     fraction's own rounding).
   - **Amplification:** where the result is 1 minus the other tail
     (`beta_reg` above the switch point, `sf` below it) and that tail is
     not small, its relative error is multiplied by the ratio of the two
     tails: at a = 0.1, b = 1e4, x = 0.00010486 `cdf` is 0.978 with an
     error of 1.14e-11, and `sf = 1 - cdf` = 0.0223 has 44 times that,
     5.0e-10 (`cdf` at the mirrored point a = 1e4, b = 0.1 likewise). Moving the switch
     to the mean a / (a + b), as finding 001's fix does, is no remedy here:
     the continued fraction then converges too slowly within 140 iterations
     (grid failures rise to 10 even with the exact prefactor; worst 9.1e-7).
   - The 140-iteration cap alone changes nothing on the grid.

## Binomial cdf and sf (added 2026-12-01)

statrs's `Binomial::cdf(k)` is `beta_reg(n - k, k + 1, 1.0 - p)` and
`sf(k)` is `beta_reg(k + 1, n - k, p)` (A&S 26.5.24), so the shapes are as
large as n. On the grid (n up to 1e8, tolerance 1e-12) `cdf` fails 92 points
and `sf` 134, all with n >= 1000, and these failures are larger than the
Beta ones:

- **Wrong answers near the mean from the 140-step cap.** With shapes of
  5e5 and more the continued fraction needs far more than 140 steps near
  the mean, and the truncated value is not even a probability: at
  n = 1e8, p = 0.5, k = 5e7 `cdf` returns -0.541 and `sf` 1.541 (true
  values 0.50004 and 0.49996); at p = 0.1 and 0.9 they are 0.18 and 0.82
  instead of 0.5; at n = 1e6, p = 0.5 the error is 2.4e-3.
- **Digits lost elsewhere** (the prefactor, cause 2): from 1e-12 up to
  3.4e-7 at n = 1e8 in both tails, for example `sf(10)` at n = 1e8,
  p = 1e-20 is 2.0e-7 off.

### Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Binomial, DiscreteCDF};

fn main() {
    let b = |n: u64, p: f64| Binomial::new(p, n).unwrap();
    println!("{:?}", b(100_000_000, 0.5).cdf(50_000_000)); // should be 0.5000398942279404
    println!("{:?}", b(100_000_000, 0.5).sf(50_000_000)); // should be 0.49996010577205957
    println!("{:?}", b(100_000_000, 0.1).cdf(10_000_000)); // should be 0.5000842211469353
    println!("{:?}", b(1_000_000, 0.5).cdf(500_000)); // should be 0.5003989421806658
    println!("{:?}", b(100_000_000, 1e-20).sf(10)); // should be 2.5052094606762436e-140
    println!("{:?}", b(9_510_791, 0.9999999999999999).sf(9_510_790)); // should be 0.9999999989440901
}
```

This is the program that was run (release and debug mode give the same
output); it gives the "Crate" column below.

| n | p | k | Method | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|---|
| 1e8 | 0.5 | 5e7 | `cdf` | -0.5409126151117607 | 0.5000398942279404 | 0.5000398942279406 | 2.1 |
| 1e8 | 0.5 | 5e7 | `sf` | 1.5409126151117607 | 0.49996010577205957 | 0.4999601057720594 | 2.1 |
| 1e8 | 0.1 | 1e7 | `cdf` | 0.18189499044933655 | 0.5000842211469353 | 0.5000842211470571 | 0.64 |
| 1e6 | 0.5 | 5e5 | `cdf` | 0.49920633442346407 | 0.5003989421806658 | 0.5003989421806654 | 2.4e-3 |
| 1e8 | 1e-20 | 10 | `sf` | 2.505208972014393e-140 | 2.5052094606762436e-140 | 2.5052094606762474e-140 | 2.0e-7 |
| 9510791 | 1 - 1.1e-16 | 9510790 | `sf` | 1.0 | 0.9999999989440901 | 0.9999999989440901 | 1.1e-9 |

The last row is off the grid (p is the double 0.9999999999999999). The
mpmath values are the dataset's routes at 50 digits (100 digits round to the
same doubles); SciPy (`scipy.stats.binom`) agrees within 2.5e-13 at every
row, and fails only 4 `cdf` and 5 `sf` points of the datasets.

### Checklist for the Binomial points

1. **Reproduced** with the program above in a fresh `cargo new` project
   (`statrs = "=0.19.1"`, release and debug mode).
2. **Arbiter checked**: the routes are `_mp_beta_sf` and `_mp_beta_cdf`
   (this finding's step 2), with 1 - p taken exactly; they are tested
   against the finite sum of pmf terms (8 points from n = 5 to 1000) and at
   the ends of the support in `reference/tests/test_functions.py`.
3. **Second opinion**: SciPy, see the table.
4. **Off-grid**: 2,000 random points (Python `random.Random(20261213)`):
   n = round(10^u) with u uniform in [0, 8]; p is 10^v with v uniform in
   [-20, 0] for half of them, 1 - 10^w with w uniform in [-12, 0] for a
   quarter (both to 6 significant digits) and uniform in (0, 1) for the
   rest; k = floor(n p + z sqrt(n p (1 - p))) with z uniform in [-12, 12]
   for 80% of them and a uniform integer in 0..n for the rest (clamped to
   0..n - 1); mpmath at 50 and 100 digits (they agreed at all). `cdf` fails
   634, from n = 1015, worst per decade of n: 1.9e-11 (1e3 to 1e4),
   3.5e-10, 1.6e-8, 1.1e-2 and 0.12 (1e7 to 1e8); `sf` fails 756, from
   n = 897: 1.5e-12, 3.0e-11, 2.1e-10, 9.8e-9, 1.1e-2 and 0.13. The cut-off
   of cause 1 shows here too: `sf` returns exactly 1 when p is within 1e-15
   of 1 (97 points, the last row above), and `cdf` returns 1 when p is below
   about 1e-15 (56 points; there 1 - p also rounds, finding 067).
5. **Root cause**, with a copy of `beta_reg` that is bit for bit equal to
   statrs's `beta_reg`, `Binomial::cdf` and `Binomial::sf` on all 1,870
   interior grid points (scratch, not committed): with the correctly rounded
   prefactor 115 of the 134 `sf` failures and 74 of the 92 `cdf` failures
   pass; 11 and 13 more need the cap removed as well (among them the -0.541
   and 0.18 above, still 2.1 and 0.64 off with the exact prefactor alone);
   8 and 5 still fail with both changes, from 1.0e-12 to 2.1e-11, all with
   n >= 1e6 (the continued fraction's own rounding). Removing the cap alone
   fixes no grid point.

## Notes

Boost.Math's `ibeta`/`ibetac` compute the prefactor with a Lanczos
approximation that combines the gamma terms before rounding, have no
cut-off near 1, and return whichever of I and 1 - I is small directly.
