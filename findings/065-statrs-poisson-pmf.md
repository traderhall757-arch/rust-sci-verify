# 065: statrs Poisson pmf and ln_pmf lose digits as the rate grows

- **Crate / version:** statrs 0.19.1 (`statrs::distribution::Poisson`,
  methods `pmf` and `ln_pmf` of `Discrete`)
- **Severity:** high (silently wrong answers: 2.5e-7 too large at
  lambda = 1e8, 3.8% at lambda = 1e14, and up to 53 times the true value
  near lambda = 6.5e14)
- **Status:** approved (Claude, checklist complete, 2026-12-01). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 127, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** 50 of the 525 points of `reference/data/poisson_pmf.jsonl`
  (tolerance 2e-13) and 33 of the 525 points of
  `reference/data/poisson_logpmf.jsonl` (tolerance 1e-13), all with
  lambda >= 500. The exact lists are `POISSON_PMF` and `POISSON_LOGPMF` in
  `crates/check-statrs/src/expected.rs`, the report is
  [reports/statrs-0.19.1.md](../reports/statrs-0.19.1.md). On the grid the
  worst errors are 3.2e-7 (`pmf`) and 2.4e-8 (`ln_pmf`), both at
  lambda = 1e8. The error grows with lambda, about like lambda ln(lambda) times
  1e-16 near the most likely counts; off the grid `pmf` fails from lambda = 44 and
  `ln_pmf` from lambda = 1529 (section "Confirmation checklist", step 4).

Every grid point with lambda <= 100 passes.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{Discrete, Poisson};

fn main() {
    let p = |l: f64| Poisson::new(l).unwrap();
    println!("{:?}", p(1e4).pmf(10_000)); // should be 0.003989389558962826
    println!("{:?}", p(1e8).pmf(100_000_000)); // should be 3.989422800689808e-5
    println!("{:?}", p(1e8).ln_pmf(100_000_000)); // should be -10.12927890601419
    println!("{:?}", p(500.0).pmf(432)); // should be 0.0001503567383770334
    println!("{:?}", p(500.0).ln_pmf(477)); // should be -4.54017468798144
    println!("{:?}", p(1e14).pmf(100_000_000_000_000)); // should be 3.9894228040143234e-8
    println!("{:?}", p(1e14).ln_pmf(100_000_000_000_000)); // should be -17.037034184162994
}
```

This is the program that was run (release and debug mode give the same
output; it also printed the lines of findings 012 and 066). It gives the
"Crate" column below.

## Expected

| lambda | k | Method | Crate | mpmath (true value) | SciPy | Rel. error |
|---|---|---|---|---|---|---|
| 1e4 | 10000 | `pmf` | 0.003989389559021335 | 0.003989389558962826 | 0.003989389558963281 | 1.5e-11 |
| 1e8 | 1e8 | `pmf` | 3.989423782860418e-5 | 3.989422800689808e-5 | 3.989423782860418e-5 | 2.5e-7 |
| 1e8 | 1e8 | `ln_pmf` | -10.129278659820557 | -10.12927890601419 | -10.129278659820557 | 2.4e-8 |
| 500 | 432 | `pmf` | 0.00015035673837699424 | 0.0001503567383770334 | 0.00015035673837706263 | 2.6e-13 |
| 500 | 477 | `ln_pmf` | -4.540174687982017 | -4.54017468798144 | -4.540174687982017 | 1.3e-13 |
| 1e14 | 1e14 | `pmf` | 4.139937718785167e-8 | 3.9894228040143234e-8 | not computed | 3.8e-2 |
| 1e14 | 1e14 | `ln_pmf` | -17.0 | -17.037034184162994 | not computed | 2.2e-3 |

The last two rows are off the grid (the 1e14 lambda is not in it).

Second opinion: SciPy (`scipy.stats.poisson.pmf` and `logpmf`) forms the same
naive sum and is wrong at most of these points too (it fails 50 `pmf` and 36
`logpmf` points of the datasets; at lambda = 1e8 it returns statrs's exact
numbers), so the second routes are mpmath ones, tested against the dataset's
route in `reference/tests/test_functions.py`:
lambda^k e^-lambda / k! with an exact integer factorial (11 points up to
k = 1000, among them lambda = 500 at k = 171 and 477), and
pmf(k) = F(k) - F(k - 1) from `mpmath.gammainc` (DLMF 8.4.10; lambda = 1e4 at
k = 1e4, lambda = 1e8 at k = 1e8 and others). At lambda = k = 1e14 Stirling's
series gives the same value: pmf = e^-(1/(12 k) - ...) / sqrt(2 pi k) =
3.98942280401432e-8.

## Confirmation checklist

1. **Reproduced** in a fresh `cargo new` project with `statrs = "=0.19.1"`
   (the program above, release and debug mode).
2. **Arbiter checked**: the generator requires mpmath at 50 and 100 digits to
   round to the same double; the route (k log(lambda) - lambda -
   loggamma(k + 1) with 100 extra bits, and its exponential) is tested
   against the product formula and against cdf differences from
   `mpmath.gammainc`, and log pmf at k = 0 against -lambda, in
   `reference/tests/test_functions.py`.
3. **Second opinion**: see "Expected".
4. **Off-grid**: 3,000 random points (Python `random.Random(20261209)`):
   lambda = 10^u with u uniform in [-3, 15]; for half of them
   k = floor(lambda + z sqrt(lambda)) with z uniform in [-40, 40] (at least
   0), for the other half k = floor(10^v) with v uniform in
   [0, log10(max(10 lambda, 10))]; reference by the dataset's route at 50
   digits. `pmf` fails 988 (from lambda = 44) and `ln_pmf` 883 (from
   lambda = 1529); none with lambda below those. Worst relative error per
   decade of lambda, `pmf`: 3.6e-13 (10 to 100), 2.2e-12, 1.5e-11, 2.6e-10,
   2.0e-9, 5.4e-8 (1e6 to 1e7), 3.0e-7, 4.3e-6, 4.3e-5, 3.7e-4, 4.8e-3, 0.05
   (1e12 to 1e13), 0.51 and 53 (1e14 to 1e15, at lambda = 6.5e14 near the
   mean). `ln_pmf`: 1.1e-12 (1e3 to 1e4), 8.2e-12, 9.6e-11, 1.2e-9, 4.7e-9,
   1.4e-7, 1.4e-6, 2.4e-5, 2.8e-4, 1.3e-3, 1.1e-2 and 0.2 (1e14 to 1e15). A
   scratch copy (not committed) that replaces the sum by Loader's
   saddle-point form, -log(2 pi k) / 2 - stirlerr(k) - bd0(k, lambda) with
   the deviance bd0 = k log(k / lambda) + lambda - k from its series near
   the mean, fails 0 `ln_pmf` points of the scan and 51 `pmf` points
   (48 with lambda from 293 to 1e5, worst 3.1e-12, which fits that version
   of bd0 forming k log(k / lambda) directly away from the mean; the other
   3 at most 2.1e-13), so the naive sum is the cause of the rest.
5. **Root cause** (from the source, `src/distribution/poisson.rs`):
   `ln_pmf` is `-self.lambda + x as f64 * self.lambda.ln() -
   factorial::ln_factorial(x)` and `pmf` is its `exp()`. Near the most
   likely counts the three terms are each about k ln(lambda) (1.8e9 at
   lambda = 1e8) and cancel to about -ln(2 pi lambda) / 2 (-10.1). Each term
   is rounded (and `ln(lambda)` is multiplied by k), so the sum carries an
   absolute error of a few units in the last place of 1.8e9, 2.4e-7, which
   becomes the relative error of `pmf` and, divided by 10.1, that of
   `ln_pmf`. At lambda = 1e14 a unit in the last place of the terms is 0.5,
   so `ln_pmf` returns -17.0 exactly. `ln_factorial` is not the problem: it
   uses a table up to 170 and `ln_gamma(x + 1)` above, and `ln_gamma` passes
   every `gammaln` grid point away from 1, 2 and the poles (finding 030). Forming the deviance
   k log(k / lambda) + lambda - k without cancellation (Loader 2000, used by
   R's `dpois`; Boost's `gamma_p_derivative` uses log1pmx) keeps every term
   small.

## Property checks (added 2026-12-06)

Part 55 checks identities between statrs's own functions over the reference
points (`crates/check-statrs/src/verify/properties.rs`, conventions section
"Property checks"). 5 property points fail through this finding's
causes: each is listed where the function this finding covers fails at one of
the points the property uses, or, for a sum or a round trip, where this
finding's cause is the only failing function the property calls. No new cause
appears.

| Distribution | Property | Failing points | List in `expected.rs` |
|---|---|---|---|
| `Poisson` | the cdf equals the running sum of the pmf | 2 | `PROPERTIES_POISSON` |
| `Poisson` | the pmf sums to 1 | 3 | `PROPERTIES_POISSON` |

## Fix

Part 127 (2026-12-26), part 13 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). `pmf` and `ln_pmf` are Loader's form (Loader (2000)): the Stirling remainder of k!, and the deviance k ln(k / lambda) + lambda - k from the exact count, in two doubles. No signature changes.

- **On the data:** all 50 `pmf` and 33 `ln_pmf` points pass, worst 1.1e-13 and 4.4e-16. The property checks pass too.
- **Off the grid** (seeds 12701, 12702, 12704 and 12705; the release beside it): none of 35,200 `pmf` and as many `ln_pmf` values is beyond the limits, worst 1.2e-13 and 6e-16; the release misses them at 13,636 and 12,946.
- **Speed:** `pmf` 36 to 55 ns instead of 15 to 32, `ln_pmf` 43 to 50 instead of 11 to 25.

## Notes

The pmf of a Poisson count with a large mean is common (event counts,
photon counts, likelihoods), and a likelihood summed over many counts
inherits the error of `ln_pmf`. statrs's `Poisson::cdf` and `sf` do not call
`pmf` (they call `gamma_ur` and `gamma_lr`; finding 012), so they are not
affected by this finding.
