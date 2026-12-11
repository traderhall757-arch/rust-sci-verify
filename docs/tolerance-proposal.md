# Proposal: tighter tolerances for the incomplete beta and gamma functions

Status: **decided and applied** (related datasets: section "Related datasets", part 65). Written as a proposal in Milestone 5,
part 60 (2026-12-11); the owner chose option 1 the same day ("Tighten to
5e-13"), and the follow-up pull request applied it: 5e-13 for `betainc`,
`betainc_switch`, `gammainc`, `gammainc_large`, `gamma_cdf` and
`gamma_sf`; `betainc_large` keeps 1e-12 and the inverses 2e-13. The
tables below are as proposed ("Now" is the tolerance before the change);
the result is under "Applied". Background: the owner
accepted 1e-12 for `gammainc` and `betainc` with a note to revisit "once a
Boost/Temme-quality implementation shows what is achievable"
(`docs/status.md`, decisions). The puruspe fix (`crates/puruspe-fix`,
`fixes/puruspe/`) is now such an implementation, so this note shows what it
achieves, what SciPy achieves, and what a tighter tolerance would cost the
other crates.

## Recommendation

| Dataset | Now | Proposed | Why |
|---|---|---|---|
| `betainc` | 1e-12 | **5e-13** | The careful prefactor leaves only the sum's rounding: the fix's worst is 1.1e-13 on the grid and 3.0e-13 on 20,000 random inputs; SciPy (Boost) is at 1.1e-13 on the grid. 5e-13 is 1.7x the fix's random worst and 4.5x SciPy's worst. |
| `betainc_switch` | 1e-12 | **5e-13** | Same function; fix 1.7e-14, SciPy 5.9e-14. |
| `betainc_large` | 1e-12 | keep **1e-12** | Points out to 30 standard deviations: SciPy is 9.1e-13 there (17 points above 2e-13), so 1e-12 is still what the reference implementation needs. The fix is 3.0e-13. |
| `gammainc`, `gammainc_large`, `gamma_cdf`, `gamma_sf` | 1e-12 | **5e-13** | The fix's worst is 1.7e-13 on the grid and 3.4e-13 on 6,300 random inputs (a from 0.01 to 1e8); SciPy's ordinary points are below 1e-13 (its few worse points are SciPy bugs already marked "SciPy wrong"). |
| `gamma_ppf`, `betaincinv` | 2e-13 | keep **2e-13** | Already tight; the fix is at 6.6e-14 and 1.4e-13. |

The tolerance would still be set from the mathematics, as
`docs/conventions.md` requires: with the prefactor formed from terms of the
size of its logarithm (DiDonato and Morris 1992, BRCOMP; 1986 for the gamma
case), what remains is the rounding of a sum or continued fraction of at
most a few hundred well-conditioned terms, a few hundred units of 2^-52
at worst. 5e-13 is about 2,300 such units, a wide margin for a careful
implementation; the forms that round large logarithms separately (up to 2.8e4 times
2^-53 on `betainc`, about 3e-12) still can, which is the distinction the
current reasons already draw.

## What it would cost

Points that pass now and would fail (crate errors from the current
`cargo test`; "now failing" counts crate-wrong plus both-wrong points that
already have findings):

| Crate and function | Dataset | Now failing | New failures at 5e-13 | at 3e-13 | at 2e-13 |
|---|---|---|---|---|---|
| `puruspe_fix::betai` | `betainc`, `betainc_switch` | 0 | 0 | 0 | 0 |
| `puruspe_fix::gammp`, `gammq` | all four gamma sets | 0 | 0 | 0 | 0 |
| `special::Beta::inc_beta` | `betainc` | 29 | 17 | 20 | 31 |
| `special::Beta::inc_beta` | `betainc_switch` | 57 | 6 | 11 | 16 |
| `statrs::function::beta::beta_reg` | `betainc` | 35 | 19 | 20 | 37 |
| `statrs::function::beta::beta_reg` | `betainc_switch` | 62 | 11 | 17 | 25 |
| `special::Gamma::inc_gamma` | `gammainc`, `gamma_cdf` | 20 | 2 | 2 | 6 |
| `statrs::function::gamma::gamma_lr` | `gammainc` | 13 | 2 | 2 | 3 |
| statrs `Gamma`, `ChiSquared`, `Erlang` `cdf` | `gamma_cdf` | 22 each | 3 each | 3 each | 5 each |
| statrs `Gamma`, `ChiSquared`, `Erlang` `sf` | `gamma_sf` | 21 each | 1 each | 2 each | 6 each |

At 5e-13 that is 25 new expected failures for `special` and 44 for statrs,
each added to the existing findings for those functions (their errors come
from the same separately rounded prefactors those findings already
describe). Two knock-on effects need a rerun, not counted above: the
statrs property checks derive their own tolerances from the cdf datasets'
(the `inverse_cdf(cdf(x))` round trip allows for the cdf's tolerance, so a
tighter cdf tolerance narrows it), and SciPy points between the old and new
tolerance become "SciPy wrong" (one more, on `gamma_sf`).

## Options

1. **Tighten as recommended** (5e-13 for `betainc`, `betainc_switch` and
   the four gamma sets; keep `betainc_large` and the inverses). A
   follow-up part would change the six dataset headers and their reasons,
   regenerate the data, and extend the `special` and statrs expected lists
   and findings. The project would then demand Boost-level accuracy for
   these functions, which the fix shows is reachable.
2. **Tighten further to 3e-13 or 2e-13.** 3e-13 is at the fix's own random
   worst for `betai` (3.0e-13) and below it for Q (3.4e-13), so it would
   make the fix fail off the grid; not recommended.
3. **Keep 1e-12** for every crate, and rely on the tighter per-crate
   bounds that CI already asserts for the fix (2e-13, 4e-13 and 2e-14 for
   the three `betai` sets; 8e-14, 1e-13, 2e-13 and 2e-13 for the gamma
   sets; in `crates/check-puruspe/src/verify.rs`). This changes nothing for
   the other crates, but the reports keep calling 9e-13 a pass.

## Evidence

From `reports/puruspe-fix-0.1.0.md` and the random checks in findings 001,
002, 034 and 057 (mpmath at 40 or 50 digits); SciPy's worst is the
harness's relative error of the SciPy values stored in the data files:

| Dataset | Points | puruspe fix worst | CI bound for the fix | SciPy worst |
|---|---|---|---|---|
| `betainc` | 639 | 1.1e-13 | 2e-13 | 1.1e-13 |
| `betainc_large` | 208 | 3.0e-13 | 4e-13 | 9.1e-13 |
| `betainc_switch` | 186 | 1.7e-14 | 2e-14 | 5.9e-14 |
| `gammainc` | 192 | 7.7e-14 | 8e-14 | 1.3e-8 (3 points above 2e-13) |
| `gammainc_large` | 51 | 8.9e-14 | 1e-13 | 0.53 (4 points) |
| `gamma_cdf` | 538 | 1.7e-13 | 2e-13 | 1.5e-7 (3 points) |
| `gamma_sf` | 538 | 1.6e-13 | 2e-13 | 1.1e-8 (4 points) |
| `gamma_ppf` | 432 | 6.6e-14 | 7e-14 | 4.7e-6 (6 points) |
| `betaincinv` | 1,620 | 1.4e-13 | 2e-13 | 0.26 (76 points) |

Random inputs, the fix's worst: `betai` 3.0e-13 (20,000 points, a and b
from 0.01 to 1e5), 1.2e-13 and 8.5e-14 (5,000 to 1e8), 2.7e-13 (9,348 with
b from 1e-4 to 1), 5.8e-14 (340 next to the mean, a and b up to 2e9, not
whole numbers); `gammp` 2.8e-13 and `gammq` 3.4e-13 (6,300, a from 0.01 to
1e8); `gammq` 2.4e-15 (3,000, a from 1e-8 to 1/2); `invgammp` 1.1e-13
(3,000); `invbetai` 2.7e-14 (1,894).

Limits that remain: `betai`'s continued fraction away from 0 and 1 with a
and b near 1,300 to 1,500 is the source of the 3.0e-13 random worst; the
gamma functions with x a subnormal number are within 4.3e-14 in spot checks
but have no grid points.

## Applied (owner's decision, 2026-12-11)

The six dataset headers and their reasons were changed in
`reference/rsv_reference/functions.py` and the data regenerated (only the
header lines changed). Thirteen datasets whose reasons borrowed the
`gammainc` or `betainc` tolerance (`beta_cdf`, `f_cdf`, `binom_cdf` and
`_sf`, `nbinom_cdf` and `_sf`, `poisson_cdf` and `_sf`, `chi_cdf` and
`_sf`, `invgamma_cdf` and `_sf`) keep 1e-12; their reasons now say it is
the tolerance as it stood before the tightening, not revisited.

New expected failures, 88 points, each under the finding that already
covers the function:

| Crate and function | Dataset | Added | Now listed | Finding |
|---|---|---|---|---|
| `special::Beta::inc_beta` | `betainc` | 17 | 46 | 014 |
| `special::Beta::inc_beta` | `betainc_switch` | 6 | 63 | 014 |
| `special::Gamma::inc_gamma` | `gamma_cdf` | 2 | 21 | 016 |
| `statrs::function::beta::beta_reg` | `betainc` | 19 | 54 | 019 |
| `statrs::function::beta::beta_reg` | `betainc_switch` | 11 | 73 | 019 |
| `statrs::function::gamma::gamma_lr` | `gammainc` | 2 | 3 | 012 |
| statrs `Gamma`, `ChiSquared`, `Erlang` `cdf` (one list) | `gamma_cdf` | 3 | 25 | 012 |
| statrs `Gamma`, `ChiSquared`, `Erlang` `sf` (one list) | `gamma_sf` | 1 | 22 | 012 |
| puruspe 0.4.4 `betai` | `betainc` | 6 | 342 | 001 |
| puruspe 0.4.4 `betai` | `betainc_switch` | 2 | 172 | 001 |
| puruspe 0.4.4 `gammp` | `gammainc` | 2 | 80 | 002 |
| puruspe 0.4.4 `gammp` | `gamma_cdf` | 3 | 158 | 002 |
| puruspe 0.4.4 `gammq` | `gamma_sf` | 6 | 186 | 034 |

That is 25 for `special` and 44 for statrs, as estimated above, plus 19
for unpatched puruspe 0.4.4, which the estimate left out (it counted only
the fix); all 19 are between 5.2e-13 and 9.6e-13, and the fix passes them.
The fix itself needed no change. The new points all have errors between
5.0e-13 and 9.9e-13 and sit where the findings already place their
causes (`special` and statrs at max(a, b) >= 100 or a = 1000). One SciPy
point on `gamma_sf` (a = 1000, x = a + 30 sqrt(a), 7.4e-13) is now "SciPy
wrong", as estimated.

## Related datasets (Milestone 6, part 65, 2026-12-11)

The owner asked for the same tightening on the related datasets after
Milestone 6 ("Add the tightening to 5e-13 after milestone 6"). The list
above names twelve; `beta_sf` and `f_sf` also took their tolerance from
`beta_cdf` and `f_cdf`, so fourteen were reviewed. Each was moved to
5e-13 only where the mathematics and the evidence allow it: a careful
method (the patched puruspe in `fixes/puruspe`, Boost-quality, run offline
on the dataset with the identity in its reason) stays within 5e-13, the
input rounding that a correct method cannot avoid stays inside 5e-13, and
SciPy (Boost) does not need more than 5e-13 across a whole range of
parameters, as it does on `betainc_large`.

| Dataset | Now | Patched puruspe worst | SciPy points in (5e-13, 1e-12] | Why |
|---|---|---|---|---|
| `beta_cdf`, `beta_sf` | **5e-13** | 1.1e-13, 1.1e-13 | 0, 0 | Same function and parameters as `betainc` (shapes up to 1e4). |
| `poisson_cdf`, `poisson_sf` | **5e-13** | 1.1e-13, 1.2e-13 | 0, 2 | Exact inputs; SciPy's two (7.3e-13 and 8.8e-13 far in the upper tail at lambda = 500 and 1000) are avoidable, like `gamma_sf`'s 7.4e-13, and become "SciPy wrong". |
| `chi_cdf`, `chi_sf` | **5e-13** | 9.6e-14, 1.4e-13 (both where x * x does not underflow; at k = 1, x <= 1e-160 the probe fails as SciPy does) | 0, 0 | Rounding x * x costs at most 2.4e-13, plus about 1e-13 for a careful method: inside 5e-13. |
| `invgamma_cdf`, `invgamma_sf` | **5e-13** | 9.8e-14, 2.9e-13 | 1, 0 | Rounding 1/x costs at most 3.4e-13, plus about 1e-13: inside 5e-13. SciPy's 7.5e-13 is the point where `gamma_sf`'s SciPy is 7.4e-13, and becomes "SciPy wrong". |
| `f_cdf`, `f_sf` | keep **1e-12** | not run | 2, 1 | Forming z = d1 x / (d1 x + d2) takes three roundings, about 1.8e-13 each at the worst-conditioned point (condition number 1648), so input rounding alone can reach about 5.4e-13, beyond 5e-13 before the incomplete beta function's own error; SciPy needs 9.9e-13 and 8.6e-13. |
| `binom_cdf`, `binom_sf` | keep **1e-12** | 1.3e-13 (cdf), 9.2e-12 (sf, n = 1e8, p = 0.999) | 1, 2 | n reaches 1e8, so the beta parameters reach 5e7, the `betainc_large` regime and beyond: SciPy needs up to 9.4e-13 there (n = 1e8, 3 standard deviations from the mean) and the patched puruspe fails even 1e-12 at one point. |
| `nbinom_cdf`, `nbinom_sf` | keep **1e-12** | 2.5e-12 (cdf; 2 points between 5e-13 and 1e-12), 4.0e-13 (sf) | 9, 5 | r reaches 1e8 and k + 1 1e18: SciPy needs up to 9.6e-13 at 14 points, all at r = 1e6 or 1e8, and the patched puruspe needs up to 9.7e-13 below 1e-12. |

The patched puruspe figures come from a scratch program (not committed;
nothing is wired in for them): `betai` and `gammp`/`gammq` evaluated at
the dataset's inputs through the identity in each tolerance reason, with
complements taken without rounding 1 - x (skipped where that was not
possible: 222 `beta_sf`, 100 `binom_cdf` and 320 `nbinom_sf` points), and
with 1/x, x * x / 2 or z formed in double precision as SciPy does. The
`f_cdf` and `f_sf` probe was not usable (it took complements as 1 minus
a value near 1), so the decision there rests on the rounding argument
and SciPy.

New expected failures, 138 points, all statrs (the only crate checked on
these datasets), each under the finding that already covers the function;
no new finding (next number stays 138):

| Crate and function | Dataset or property | Added | Now listed | Finding |
|---|---|---|---|---|
| statrs `Beta::cdf` | `beta_cdf` | 59 | 215 | 019 (58 large-shape, 1 exactly 1 next to x = 1) |
| statrs `Beta::sf` | `beta_sf` | 55 | 184 | 019 |
| statrs `Beta`: `cdf + sf = 1` | `beta_cdf`, `beta_sf` | 10 | 43 | 019 |
| statrs `Beta`: `inverse_cdf(cdf(x))` round trip | `beta_cdf` | 4 | 135 | 020 |
| statrs `InverseGamma::cdf` | `invgamma_cdf` | 1 | 9 | 012 |
| statrs `InverseGamma::sf` | `invgamma_sf` | 3 | 13 | 012 |
| statrs `Poisson::cdf` | `poisson_cdf` | 3 | 27 | 012 |
| statrs `Poisson::sf` | `poisson_sf` | 2 | 30 | 012 |
| statrs `Poisson`: cdf = running sum of pmf | `poisson_cdf` | 1 | 2 | 012 |

The new `cdf` and `sf` points have errors from 5.2e-13 to 1.0e-12, at
max(a, b) >= 100 for `Beta` and a or lambda >= 500 for the gamma family,
where the findings already place their causes. statrs `Chi` passes the
new tolerance with no new failure. The round trip's four points are
statrs's `inverse_cdf` errors that the wider allowance hid: the round
trip allows for the cdf's own tolerance, so a tighter cdf tolerance
narrows it.
