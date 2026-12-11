# 002: puruspe::gammp returns NaN for a >= 100, and is inaccurate elsewhere

- **Crate / version:** puruspe 0.4.4
- **Severity:** medium (NaN instead of a value; no silently wrong large errors),
  plus a low-severity accuracy loss
- **Status:** approved by owner (2026-10-14); extended to `gammainc_large`
  and root cause found 2026-10-15 (Claude, checklist complete; section
  "Extension"); extended to `gamma_cdf` and to `gammq` on `gamma_sf`, and
  groups 2 and 3 confirmed, 2026-10-15 (Claude, checklist complete;
  section "Extension 2"); fixed in `crates/puruspe-fix` by patch 0004,
  2026-12-11 (Milestone 5, part 58; section "Fix"), since part 60 part of
  the combined patch `fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch`
- **Affected inputs:** 80 of 192 points of `reference/data/gammainc.jsonl`
  (tolerance 5e-13 since the owner tightened it on 2026-12-11 (1e-12 before)); the exact list is `GAMMP` in
  `crates/check-puruspe/src/expected.rs`, the report is
  [reports/puruspe-0.4.4.md](../reports/puruspe-0.4.4.md).
  1. **NaN** (8 points), all with a >= 100 and 0.2a <= x < a:
     (100, 20), (100, 50), (200, 50), (200, 100), (500, 100), (500, 200),
     (1000, 200), (1000, 500). The true values range from 3.2e-10 down to 0
     (P(1000, 200) underflows).
  2. **Accuracy loss** (71 points): relative errors from 5e-13 up to 4.9e-11, for
     every a on the grid (0.1 to 1000). SciPy's worst error on the same grid is
     3.5e-13.
  3. **Subnormal result flushed to zero** (1 point): P(200, 2) = 2.785e-316 is
     returned as 0. SciPy also returns 0 here (verdict "both wrong"); under
     [the error metric](../docs/conventions.md#the-error-metric) that is a
     relative error of 1.3e-8. Low severity.

  Also 25 of 51 points of `reference/data/gammainc_large.jsonl` (a >= 1e8,
  tolerance 5e-13, 1e-12 before 2026-12-11; list `GAMMP_LARGE`, added
  2026-10-15):
  4. **NaN** (19 points): every grid point with 0.2a <= x <= a - 1, at
     every shape from 1e8 to 1e20, including x = a - sqrt(a) (true
     P = 0.159) and the points where P rounds to 0. In general: NaN for
     every a >= 100 and 0.2a <= x <= a - 1 (section "Root cause").
  5. **Accuracy loss near the mean** (6 points, x = a, a + sqrt(a) and
     a + 3 sqrt(a) at a = 1e8 and 1e9): up to 1.0e-7 (a = 1e8) and
     1.5e-6 (a = 1e9). Off the grid it reaches 1.3e-5 (a from 1e9 to
     1e10).
  Also 158 of 538 points of `reference/data/gamma_cdf.jsonl` (P(a, x) with
  rate 1, tolerance 5e-13, 1e-12 before 2026-12-11; list `GAMMP_CDF`, added
  2026-10-15): 23 NaN (group 1's region, a = 100 to 1e6), 123 accuracy losses (group 2, a = 0.01
  to 100, worst 1.0e-10 at a = 100, x = 0.1), 11 near the mean (group 5's
  quadrature, a = 100 to 1e6, worst 1.1e-9 at a = 1e6, x = a) and 1 flushed
  subnormal (group 3, P(50, 1e-5) = 3.3e-315; SciPy flushes it too). Its
  other 20 failures there (0 for x < a 2^-52) are
  [finding 034](034-puruspe-gammq.md).

  Tightening the tolerance to 5e-13 (2026-12-11) added 5 points of group 2's
  accuracy loss to the lists: P(1, 2) (8.2e-13) and P(5, 10) (5.2e-13) on
  both `gammainc` and `gamma_cdf`, and P(20, 24.47) (8.6e-13) on `gamma_cdf`.
  The combined patch passes them.

  `gammq` uses the same quadrature: 43 of 538 points of
  `reference/data/gamma_sf.jsonl` (list `GAMMQ_APPROX`), all with a >= 100
  and 0.2a <= x <= a + 20 (sqrt(a) + 1): 23 NaN (x <= a - 1, e.g.
  `gammq(100, 50)`, true value 0.99999999968) and 20 accuracy losses above
  the mean (worst 1.2e-9 at a = 1e6, x = a + sqrt(a)). Its other 186
  failures are [finding 034](034-puruspe-gammq.md).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add puruspe@=0.4.4
fn main() {
    println!("{:?}", puruspe::gammp(500.0, 100.0)); // NaN, should be 3.8087542289264636e-178
    println!("{:?}", puruspe::gammp(100.0, 50.0)); // NaN, should be 3.200065324585125e-10
    println!("{:?}", puruspe::gammp(50.0, 50.0)); // 0.518808315446501, should be 0.5188083154720433
}
```

## Expected

| Input (a, x) | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| (100, 20) | NaN | 3.488878669689653e-37 | 3.488878669689553e-37 | inf |
| (100, 50) | NaN | 3.200065324585125e-10 | 3.2000653245851495e-10 | inf |
| (500, 100) | NaN | 3.8087542289264636e-178 | 3.8087542289263496e-178 | inf |
| (1000, 500) | NaN | 3.2982727970671e-86 | 3.298272797068251e-86 | inf |
| (50, 50) | 0.518808315446501 | 0.5188083154720433 | 0.5188083154720433 | 4.9e-11 |
| (0.1, 1) | 0.9758726562860744 | 0.9758726562736723 | 0.9758726562736721 | 1.3e-11 |
| (200, 2) | 0.0 | 2.7852507e-316 | 0.0 | 1.3e-8 |

Second opinion for the `gammainc_large` points: SciPy (`scipy.special.gammainc`)
agrees with mpmath within 2.7e-15 except at x = a - 10 sqrt(a) and
a - 30 sqrt(a) for a = 1e8 and 1e9, where it is off too (the 4 "both wrong"
points); there numerical integration of the defining integral confirms the
dataset's route (`test_gammainc_large_matches_numerical_integration` in
`reference/tests/test_functions.py`).

| Input (a, x) | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|
| (1e8, 99990000) | NaN | 0.15865525352814383 | 0.15865525352814386 | inf |
| (1e8, 9e7) | NaN | 0.0 | 0.0 | inf |
| (1e8, 99700000) | NaN | 1.990882289646706e-198 | 1.9861345555962874e-198 | inf |
| (1e9, 1e9) | 0.5000034596065188 | 0.5000042052208701 | 0.5000042052208701 | 1.5e-6 |

The reproduction for these is in [finding 033](033-puruspe-ln-gamma.md)
(one program, run in a fresh `cargo new` project with `puruspe = "=0.4.4"`,
release and debug mode).

## Root cause (2026-10-15)

From the source (`src/gamma.rs`, `gammpapprox`, used for a >= 100 and
x >= 0.2a), confirmed by experiment:

- **NaN** (groups 1 and 4): Numerical Recipes' `gammpapprox` integrates
  from x to an end point `xu`; below the mean (x <= a - 1) `xu` is
  max(0, min(a - 1 - 7.5 sqrt(a - 1), x - 5 sqrt(a - 1))), which is less
  than x. There the product `sum * (xu - x) * exp(..)` is negative and
  Numerical Recipes returns P = -ans. puruspe's log-sum-exp rewrite takes
  `(xu - x).ln()` of the negative number, so the result is NaN for every
  such point, whatever P is. A Python copy of the function that uses
  ln|xu - x| and P = ans has no NaN on 205 random points of that region
  (`random.Random(20261025)`: a = 10^u with u uniform in [2, 9],
  x = a + z sqrt(a) with z uniform in [-8, 0], plus the grid's NaN points;
  true values below 1e-290 left out); its worst error is 2.9e-6, the floor
  below.
- **Accuracy loss near the mean** (group 5): two causes of the same size.
  The scale `a1 * (lna1 - 1) - gln` subtracts terms of size a ln a (2e10
  at a = 1e9) whose spacing of doubles is about 4e-6, plus `ln_gamma`'s own
  error ([033](033-puruspe-ln-gamma.md)); and the 18-point Gauss-Legendre
  rule is not exact. A Python copy of `gammpapprox` (it matches the crate
  bit for bit at 56 of 60 random points with a from 1e5 to 1e10 and x from
  the mean to 5 sd above, `random.Random(20261024)`, and within 6.3e-16 at
  the other 4, where Python's and Rust's `exp`/`ln` differ) has a worst
  error of 1.3e-6; with the scale computed exactly 3.6e-6, with the
  integral computed exactly 2.6e-6, with both exact 0.
- **Accuracy loss elsewhere** (group 2): the leads below.

## Extension (2026-10-15): confirmation checklist

1. **Reproduced**: see above.
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits
   to round to the same double; the `gammainc_large` route (the positive
   series DLMF 8.7.1 and Legendre's continued fraction DLMF 8.9.2) is tested
   against numerical integration at the bulk points, including the four
   where SciPy is off.
3. **Second opinion**: see above.
4. **Off-grid**: random points with a = 10^u (6 significant digits) and
   x = a + z sqrt(a), z uniform in [-40, 40] (60%), or x = a 10^v, v
   uniform in [-3, 0.3] (40%); reference by the dataset's route at 30
   digits:
   - `random.Random(20261021)`, 1,000 points, u uniform in [2, 6]: NaN at
     all 354 points with 0.2a <= x <= a - 1 and nowhere else; with
     x > a - 1, 21 of 315 fail, worst 1.5e-10; with x < 0.2a, 45 of 331
     fail (groups 2 and 3, worst 1.7e-10 among values above 1e-306;
     results up to 3.0e-307 are returned as 0);
   - `random.Random(20261022)`, 300 points, u uniform in [2, 10]: NaN at all
     108 points of that region and nowhere else; 6 of 92 fail above it
     (worst 4.8e-10), 14 of 100 below 0.2a (worst 1.7e-10);
   - `random.Random(20261023)`, 200 points near the mean, u uniform in
     [5, 10], x = a + z sqrt(a) with z uniform in [0, 5]: 154 fail; worst
     per decade of a 3.1e-10 (1e5), 9.2e-9, 3.1e-8, 7.6e-7 and 1.3e-5
     (1e9 to 1e10).
5. **Root cause**: see above. Severity stays medium: NaN instead of a value,
   and an accuracy loss.

## Fix

**Fix 0004 (Milestone 5, part 58, 2026-12-11).**
Patch 0004 (in git history, commit `ab6e5b7`; since part 60 part of [the combined patch](../fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch)),
applied on top of 0001 to 0003, rewrites `gammp` and `gammq`:

- **Prefactor.** x^a e^-x / Gamma(a) is formed as R(a) exp(-a g((x - a) / a)),
  with R(a) = a^a e^-a / Gamma(a) and g(t) = t - ln(1 + t) from patch 0003's
  helpers, so no term is larger than the result's logarithm (DiDonato and
  Morris, ACM TOMS 12 (1986) 377-393). This replaces
  `a ln x - x - ln_gamma(a)`, whose terms reach 2e9 at a = 1e8.
- **Large a.** For a >= 20 and |x - a| <= 0.4a the result is Temme's uniform
  expansion, 1/2 erfc(sqrt(a g)) plus a correction series in 1/a (Temme,
  SIAM J. Math. Anal. 10 (1979) 757-766; DLMF 8.12.3-8.12.10). Its 12
  coefficient functions were computed as exact rationals from those
  formulas and checked against the published c0, c1(0) and c2(0); the
  truncation error is below 1e-17 of the correction in that region. The
  quadrature `gammpapprox` and its NaN are gone.
- **Shortcuts.** The cut-offs at x < a 2^-52, x > a + 20 (sqrt(a) + 1) and
  `log_result < -700` are removed; the series and continued fraction
  converge quickly there. x = infinity gives P = 1, Q = 0.
- **Smaller tail first.** Each function computes the smaller of P and Q
  directly and the other as 1 minus it.

No Boost, TOMS or other code is copied. The patch adds regression
inputs to puruspe's `tests/gamma_test.rs`, including `gammp(100, 50)`
(NaN before) and `gammq(1, 50)` (0 before). Verified as `puruspe_fix::gammp`
and `puruspe_fix::gammq` (report
[reports/puruspe-fix-0.1.0.md](../reports/puruspe-fix-0.1.0.md)):

| Dataset | puruspe 0.4.4: failing points, worst | with 0001 to 0004: failing points, worst |
|---|---|---|
| `gammainc` (192), `gammp` | 78, NaN (8 NaN; 4.9e-11 otherwise) | 0, 7.7e-14 |
| `gammainc_large` (51), `gammp` | 25, NaN (19 NaN; 1.5e-6 otherwise) | 0, 8.9e-14 |
| `gamma_cdf` (538), `gammp` | 175, NaN (23 NaN; 0 instead of 0.635 at a = 0.01, x = 1e-20) | 0, 1.7e-13 |
| `gamma_sf` (538), `gammq` | 223, NaN (23 NaN; 1 instead of 0.365, 0 instead of 1.9e-22) | 0, 2.3e-13 |

CI bounds the worst error per dataset at 8e-14, 1e-13, 2e-13 and 3e-13.
**Random check** (Python `random.Random(20261212)`, 6000 points, a
log-uniform from 0.01 to 1e6, half with x = a + z sqrt(a), z uniform in
[-35, 35], half with x = a 10^u, u uniform in [-3, 2]; and
`random.Random(20261213)`, 300 points with a from 1e6 to 1e8; mpmath
through the `gamma_cdf` and `gamma_sf` routes): with 0004, none above
1e-12, worst 2.8e-13 for P and 3.4e-13 for Q; puruspe 0.4.4 fails 2,557 for
P and 4,135 for Q, with NaN. **Not covered by the grid:** a below 0.01,
where Q = 1 - P for x < a + 1 loses about 2^-53 / Q relative (about 1e-10
at a = 1e-5), and x below about 2.2e-308 a, where x / a is a rounded
subnormal number; a small-a formula, as Boost uses, and grid points there
are left for a later part.

**Small a (Milestone 5, part 60, 2026-12-11).** The combined patch
[fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch](../fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch)
(patches 0001 to 0005 folded into one, with this and the `betai` change of
finding [001](001-puruspe-betai.md)) adds `gammq_small_a`: for a < 1/2 and
x < a + 1, Q is formed from the series of P (DLMF 8.7.1 with 8.2.1) as
-expm1(a ln x - ln Gamma(1 + a)) minus a positive series, both parts of the
size of Q, with ln Gamma(1 + a) from `ln_gamma`'s series next to 2; DiDonato
and Morris, ACM TOMS 12 (1986) 377-393, use the same split. No code is
copied. On 3,000 random points (a log-uniform from 1e-8 to 0.49, x uniform
below a + 1 or a + 1 times 10^u with u from -12 to 0; mpmath at 40 digits)
Q is within 2.4e-15; with patch 0004 alone the worst was 7.0e-7 and 1,642
points were above 1e-12. On the grid `gamma_sf` improves from 2.3e-13 to
1.6e-13 and CI now bounds it at 2e-13. The patch adds two regression
inputs, Q(1e-8, 1) and Q(0.01, 1), to puruspe's `tests/gamma_test.rs`.
The other limit above, x below about 2.2e-308 a, is unchanged; there P is
x^a / Gamma(1 + a) with x / a a subnormal number, and spot checks at
x = 1e-310 and 1e-308 with a from 0.3 to 1 are within 4.3e-14.

`puruspe` 0.4.4 itself is unchanged and still fails as listed above.

## Notes

The true values come from `mpmath.gammainc(a, 0, x, regularized=True)`, tested
against the finite sum Q(a, x) = e^-x sum_{k<a} x^k/k! for integer a (DLMF
8.4.10), including P(500, 100), in `reference/tests/test_functions.py`.

Leads for the accuracy loss of group 2 (the NaN is diagnosed above;
confirmed in "Extension 2"):

- The accuracy floor of about 1e-11 matches the one in `betai`
  ([001](001-puruspe-betai.md)); both use the same short Lanczos `ln_gamma`.

## Extension 2 (2026-10-15): `gamma_cdf`, `gammq`, and groups 2 and 3 confirmed

`gammp` now also runs on `gamma_cdf` (the gamma distribution's cdf with
rate 1, which is P(a, x) on a wider grid: x down to 1e-300, shapes up to
1e6) and `gammq` on `gamma_sf` (finding 034 has the details of `gammq`).

1. **Reproduced**: the program in [finding 034](034-puruspe-gammq.md)
   (fresh `cargo new` project, `puruspe = "=0.4.4"`, release and debug)
   prints NaN for `gammq(100, 50)` and 0.15865521344059652 instead of
   0.15865521363165971 for `gammq(1e6, 1001000)`.
2. **Arbiter checked**: the `gamma_cdf` / `gamma_sf` routes (series DLMF
   8.7.1, continued fraction DLMF 8.9.2) are tested against
   `mpmath.gammainc`, the finite sum DLMF 8.4.10 and closed forms
   (finding 012); mpmath at 50 and 100 digits agrees at every point.
3. **Second opinion**: SciPy agrees with mpmath within 3.5e-13 at every
   listed point except P(50, 1e-5) (subnormal, SciPy flushes it too) and
   P(1e6, 990000) (SciPy off by 2.1e-10; the finite sum confirms mpmath,
   see the dataset's tolerance note).
4. **Off-grid**: the 2,000 random points of finding 034 (`random.Random(20261030)`)
   for `gammq`: NaN at all 149 points with a >= 100 and
   0.2a <= x <= a - 1 and nowhere else; the quadrature region above the
   mean fails 175 of 175 (worst 1.8e-9).
5. **Root cause of groups 2 and 3, confirmed.** A copy of `gammp`, `gammq`,
   `gser`, `gcf` and `gammpapprox` (scratch crate, not committed) matches
   the crate bit for bit on `gammainc`, `gamma_cdf` and `gamma_sf`. Replacing
   `ln_gamma` in the prefactor of `gser` and `gcf` by libm's `lgamma`
   (about 1 ulp) and dropping their `log_result < -700.0` shortcut (which
   returns 0 for results below about 1e-304) leaves on `gammainc` only the
   8 failures of the quadrature region (from 78) and on `gamma_cdf` only
   the 30 of the quadrature region (from 175, after also dropping the
   x < a 2^-52 shortcut of finding 034). So group 2 is
   [finding 033](033-puruspe-ln-gamma.md)'s `ln_gamma` error (an absolute
   error in ln Gamma(a) is a relative error in P), amplified by 1 - Q
   where `gammp` subtracts the continued fraction from 1; group 3 is the
   -700 shortcut.
