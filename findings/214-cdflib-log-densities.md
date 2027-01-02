# 214: cdflib gamma, chi-squared, beta and binomial densities lose digits as the parameters grow

- **Crate / version:** cdflib 0.4.4 (`Gamma::pdf`, `ChiSquared::pdf`, `Beta::pdf`, `Binomial::pmf`, `Binomial::ln_pmf`)
- **Severity:** high (silently wrong: 0.4% off at a shape of 1e12, 6 to 13 times off at 1e15); low below a shape of about 1e8
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** large parameters. The relative error grows with them: about 1e-13 from a shape of a few hundred on, 1e-8 at 1e8, 0.4% at 1e12. Beta densities from a parameter of about 1000 on
  (up to 2e-7 at 1e9) and binomial ones from about 1e4 trials on (9e-8 at 1e9). `StudentsT` and `Normal` densities are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::traits::{Continuous, Discrete};
use cdflib::{Beta, Binomial, ChiSquared, Gamma};
fn main() {
    for a in [1e4, 1e8, 1e12, 1e15] {
        println!("Gamma({a:e}).pdf(mean) = {:e}", Gamma::new(a, 1.0).pdf(a));
    }
    println!("ChiSquared(1e15).pdf(mean) = {:e}", ChiSquared::new(1e15).pdf(1e15));
    println!("Beta(1e10, 1e10).pdf(0.5) = {:e}", Beta::new(1e10, 1e10).pdf(0.5));
    println!("Binomial(1e8, 0.5).pmf(5e7) = {:e}", Binomial::new(100_000_000, 0.5).pmf(50_000_000));
}
```

Output:

```text
Gamma(1e4).pdf(mean) = 3.989389558963281e-3
Gamma(1e8).pdf(mean) = 3.989422831707782e-5
Gamma(1e12).pdf(mean) = 4.0053337122565117e-7
Gamma(1e15).pdf(mean) = 2.061153622438558e-9
ChiSquared(1e15).pdf(mean) = 1.1253517471925912e-7
Beta(1e10, 1e10).pdf(0.5) = 1.1283805789830271e5
Binomial(1e8, 0.5).pmf(5e7) = 7.978845559718441e-5
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| Gamma(1e4).pdf(1e4) | 3.989389558963281e-3 | 3.989389558962826e-3 | 3.989389559021335e-3 (also wrong) |
| Gamma(1e8).pdf(1e8) | 3.989422831707782e-5 | 3.989422800689808e-5 | 3.989422831707782e-5 (also wrong) |
| Gamma(1e12).pdf(1e12) | 4.0053337122565117e-7 | 3.9894228040139945e-7 | 4.0053337122565117e-7 (also wrong) |
| Gamma(1e15).pdf(1e15) | 2.061153622438558e-9 | 1.2615662610100799e-8 | 2.061153622438558e-9 (also wrong) |
| ChiSquared(1e15).pdf(1e15) | 1.1253517471925912e-7 | 8.920620580763854e-9 | 6.023573837886479e-8 (also wrong) |
| Beta(1e10, 1e10).pdf(0.5) | 112838.05789830271 | 112837.91670814078 | 112837.91670814066 |
| Binomial(1e8, 0.5).pmf(5e7) | 7.978845559718441e-5 | 7.97884558808154e-5 | 7.97884558808154e-5 |

SciPy's gamma and chi-squared densities have the same fault, so the second route there is Stirling's series: the density at the mean is (1 - 1 / (12 a) + 1 / (288 a^2)) / sqrt(2 pi a), which gives the mpmath values to 15 digits or more.

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. The densities are in the saddle-point form (C. Loader, Fast and accurate computation of binomial probabilities, 2000): a factor of Stirling's remainders times the exponential of a deviance, which is computed in two doubles (`src/tails/terms.rs`). Where a shape or the argument is next to the ends of the doubles (1e-290), the old form stays. All points of `gamma_pdf`, `gamma_logpdf`, `chi2_pdf`, `beta_pdf`, `binom_pmf` and `binom_logpmf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 1.2e-13).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401, 13413 to 13415 and 13417, the release is wrong at 784 of 5,669 values of `Binomial::pmf` and 277 of 5,820 of `ln_pmf`; the fix at none. A density takes up to 0.5 microseconds, 2.6 to 5 times as long.

## Notes

- Root cause: the logarithm of the density is a sum of huge terms that cancel, and its exponential turns their absolute rounding error into a relative one: `src/dist/gamma.rs:543-560`, `chi_squared.rs:409-435`, `beta.rs:468-487` and `binomial.rs:431-465` (a ln x - x - ln Gamma(a) and the like; at a = 1e15 the terms are 3.4e16, whose spacing is 4). Loader's saddle-point form (2000) avoids it; the crate's own `StudentsT` density uses `beta_log`'s small remainders and is right.
- Checklist step 2: the density routes in `reference/rsv_reference/functions.py` are tested in `reference/tests/test_functions.py` (parts 43 and 95) against the direct products with mpmath's gamma function, closed forms, exact fractions and, for the binomial, differences of tail values.
- Failing points: 76 of 1,162 on `gamma_pdf`, 63 of 1,032 on `chi2_pdf`, 66 of 1,985 on `beta_pdf`, 78 of 1,222 on `binom_pmf` and 59 of 1,222 on `binom_logpmf`; lists `GAMMA_PDF`, `CHI2_PDF`, `BETA_PDF`, `BINOM_PMF` and `BINOM_LN_PMF` in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): 600 points each. Seed 10203, gamma, a 10^U(0, 12): 450 fail (143 by more than 1e-6, worst 4.6e-3). Seed 10204, chi-squared: 474 (worst 3.0e-3). Seed 10205, beta, a and b from 1 to 1e9: 310 (worst 1.6e-7). Seed 10206, binomial, n up to 1e9: 315 (worst 9.2e-8). Seed 10209, Student's t, 800 densities and 800 log densities: none.
- The log densities of `Gamma`, `ChiSquared` and `Beta` have no dataset, because they pass through 0; they are the same sums.
- Gap-map rows `scipy.stats.gamma.pdf`, `chi2.pdf`, `beta.pdf`, `binom.pmf` and `binom.logpmf`; cdflib is not listed there as a match, checked because the crate is already in the build.
- Nothing was sent to the crate's authors.
