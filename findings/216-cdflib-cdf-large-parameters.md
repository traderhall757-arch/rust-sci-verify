# 216: cdflib gamma and binomial tails are off by about 1e-12 for shapes above 1e6

- **Crate / version:** cdflib 0.4.4 (`Gamma::cdf`, `Gamma::ccdf`, `ChiSquared::cdf`, `ChiSquared::ccdf`, `Binomial::cdf`, `Binomial::ccdf`)
- **Severity:** low (tiny inaccuracy: up to 1.4e-12 for gamma and 3.1e-12 for binomial tails)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** tails far from the mean with a shape of about 1e6 or more, and binomial tails with about 1e8 trials.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::traits::{ContinuousCdf, DiscreteCdf};
use cdflib::{Binomial, Gamma};
fn main() {
    println!("Gamma(1e6).cdf(970000) = {:e}", Gamma::new(1e6, 1.0).cdf(970000.0));
    println!("Gamma(1e6).ccdf(1030000) = {:e}", Gamma::new(1e6, 1.0).ccdf(1030000.0));
    let b = Binomial::new(100_000_000, 0.1);
    println!("Binomial(1e8, 0.1).cdf(9970000) = {:e}", b.cdf(9_970_000));
    println!("Binomial(1e8, 0.1).ccdf(10030000) = {:e}", b.ccdf(10_030_000));
}
```

Output:

```text
Gamma(1e6).cdf(970000) = 4.920908778586466e-202
Gamma(1e6).ccdf(1030000) = 3.262430144874784e-194
Binomial(1e8, 0.1).cdf(9970000) = 7.300501109465002e-24
Binomial(1e8, 0.1).ccdf(10030000) = 7.952134747429186e-24
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| Gamma(1e6).cdf(970000) | 4.920908778586466e-202 | 4.920908778591162e-202 | 4.920908778590907e-202 |
| Gamma(1e6).ccdf(1030000) | 3.262430144874784e-194 | 3.262430144876734e-194 | 3.262430144876991e-194 |
| Binomial(1e8, 0.1).cdf(9970000) | 7.300501109465002e-24 | 7.30050110944231e-24 | 7.30050110946145e-24 (2.6e-12 off) |
| Binomial(1e8, 0.1).ccdf(10030000) | 7.952134747429186e-24 | 7.952134747454039e-24 | 7.952134747467882e-24 (1.7e-12 off) |

For the binomial rows SciPy is off by as much, so the second route is the sum of the probabilities themselves, from the limit outwards, at 50 digits: it gives the mpmath values.

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. From shapes of 1,000 on, where CDFLIB's ratios lose digits, the tail is the density's leading term, whose exponent is a deviance in two doubles, times an integral without cancellation, by the double exponential rule (H. Takahasi and M. Mori, Publ. RIMS 9 (1974) 721-741) (`src/tails/`). All points of `gamma_cdf`, `gamma_sf`, `binom_cdf` and `binom_sf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 1.1e-13).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401, 13413, 13414, 13417 and, for shapes from 1e3 to 3e8, 13421 to 13424: the fix is wrong at no point (worst 2.6e-14 for large shapes), the release at 157 of about 1,600 large ones, by up to 3.7e-11.

What changes for users: tails are as fast as before below 1,000; for parameters of 10,000 times the usual size a gamma tail takes 3.1 instead of 0.08 microseconds, a beta tail 6.7 instead of 0.23 and a binomial one 5.5 instead of 0.18.

## Notes

- Root cause (a lead, not separated): the prefactor x^a e^-x / Gamma(a) (`rcomp`/`brcomp` of CDFLIB, `src/special/gamma.rs` and `beta.rs`) is the exponential of -a (x/a - 1 - ln(x/a)) and its beta counterpart; at an exponent of -460 one rounding error of it is already 1e-13, and here the exponent is formed from a rounded ratio times a shape of 1e6 to 1e8.
- Checklist step 2: the cdf and sf routes in `reference/rsv_reference/functions.py` are tested in `reference/tests/test_functions.py` against `mpmath.gammainc` and finite sums.
- Failing points: 1 of 538 on `gamma_cdf`, 2 of 538 on `gamma_sf` (each for `Gamma` and for `ChiSquared` at df = 2a), 2 of 1,222 on `binom_cdf` and 2 on `binom_sf`; lists `GAMMA_CDF_DIGITS`, `GAMMA_CCDF_DIGITS`, `BINOM_CDF` and `BINOM_CCDF` in `crates/check-cdflib/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10210, 500 gamma points, a up to 1e7: 3 lower and 12 upper tails fail, all with a above 1.4e6, worst 1.4e-12. Seed 10225, 300 binomial points, n up to 1e8: 2 lower and 1 upper, at most 2.5e-12. Seed 10238, 300 far binomial tails: 8, at most 2.1e-12.
- Gap-map rows `scipy.stats.gamma.sf`, `chi2.cdf`, `chi2.sf`, `binom.cdf` and `binom.sf`; cdflib is not listed there as a match, checked because the crate is already in the build.
- Nothing was sent to the crate's authors.
