# 246: scirs2-stats default ContinuousDistribution::ppf stops at 1e-12, so most quantiles are wrong after 9 to 12 digits and small ones entirely

- **Crate / version:** scirs2-stats 0.6.6 (the default `ppf` and `ppf_array` of the trait `traits::ContinuousDistribution`, used by any distribution that does not bring its own)
- **Severity:** high (silently wrong: mostly by 1e-13 to 1e-9 at ordinary probabilities, without a right digit for small probabilities and very small units)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) every p: the search ends as soon as cdf(x) is within 1e-12 of p, so x is off by up to 1e-12 divided by the density. (2) p below about 1e-10: few digits, and below 1e-12 none; for a support that starts at 0 the result is 0 or negative.
  (3) p close to 1. (4) Distributions in very small units: with scale 1e-100 most results are 7.9e-30, and p within 1e-12 of 1 gives 5 already with scale 1e-20. (5) p = 1 on an infinite support gives 16.25 or a similar number, not infinity; NaN gives -10.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6
use scirs2_core::ndarray::Array1;
use scirs2_stats::error::StatsResult;
use scirs2_stats::traits::{ContinuousDistribution, Distribution};

/// A user distribution, exponential with rate 2, in units of `unit`; ppf is the trait's default.
struct Exponential { unit: f64 }

impl Distribution<f64> for Exponential {
    fn mean(&self) -> f64 { self.unit / 2.0 }
    fn var(&self) -> f64 { self.unit * self.unit / 4.0 }
    fn std(&self) -> f64 { self.unit / 2.0 }
    fn rvs(&self, _size: usize) -> StatsResult<Array1<f64>> { Ok(Array1::zeros(0)) }
    fn entropy(&self) -> f64 { f64::NAN }
}

impl ContinuousDistribution<f64> for Exponential {
    fn pdf(&self, x: f64) -> f64 { if x < 0.0 { 0.0 } else { 2.0 / self.unit * (-2.0 * x / self.unit).exp() } }
    fn cdf(&self, x: f64) -> f64 { if x < 0.0 { 0.0 } else { -(-2.0 * x / self.unit).exp_m1() } }
}

fn main() {
    for (unit, p) in [(1.0, 0.75), (1.0, 1e-5), (1.0, 1e-10), (1.0, 1e-15), (1.0, 1.0 - 1e-10), (1.0, 1.0), (1.0, f64::NAN), (1e-100, 0.75)] {
        let exact = -(-p).ln_1p() * unit / 2.0;
        println!("unit {unit:e}, p = {p:?}: {:?} (true {exact:e})", Exponential { unit }.ppf(p).unwrap());
    }
}
```

Output:

```text
unit 1e0, p = 0.75: 0.6931471805592082 (true 6.931471805599453e-1)
unit 1e0, p = 1e-5: 5.000024998480512e-6 (true 5.000025000166669e-6)
unit 1e0, p = 1e-10: 5.002220859751105e-11 (true 5.00000000025e-11)
unit 1e0, p = 1e-15: 0.0 (true 5.000000000000003e-16)
unit 1e0, p = 0.9999999999: 11.51123046875 (true 1.1512925423600045e1)
unit 1e0, p = 1.0: 16.25 (true inf)
unit 1e0, p = NaN: -10.0 (true NaN)
unit 1e-100, p = 0.75: 7.888609052210118e-30 (true 6.931471805599454e-101)
```

## Expected

| Exponential, rate 2 | Crate | mpmath (true value) | SciPy generic `rv_continuous.ppf` |
|---|---|---|---|
| p = 0.75 | 0.6931471805592082 | 0.69314718055994531 | 0.6931471805599454 |
| p = 1e-5 | 5.000024998480512e-6 | 5.0000250001666683e-6 | 5.000025002541758e-6 (also wrong) |
| p = 1e-10 | 5.002220859751105e-11 | 5.0000000002500002e-11 | 5.000000005e-11 (also wrong) |
| p = 1e-15 | 0 | 5.0000000000000029e-16 | 0 (also wrong) |
| p = 1 - 1e-10 | 11.51123046875 | 11.512925423600045 | 11.512925296215256 (also wrong: without its `_sf` it uses 1 - F) |
| p = 1 | 16.25 | infinity | inf |
| p = NaN | -10 | undefined | nan |
| p = 0.75, unit 1e-100 | 7.888609052210118e-30 | 6.9314718055994532e-101 | 6.7e-15 (also wrong) |

Second opinion where SciPy is wrong too: the series p/2 + p^2/4 + p^3/6 of -ln(1 - p)/2, and the first row.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). The default searches down to neighbouring numbers, by halving in the logarithm while the
bracket spans more than a factor of 4. For p > 1/2 it searches on the upper tail. The trait gets two provided methods for this, which nobody has to write: `support` (default: the whole line) gives the answer for p = 0 and 1, and `upper_tail` (default: 1 - cdf) can bring the digits that
1 - cdf loses. The default `ContinuousCDF::isf` searches in the same way for q < 1/2; in the crate only `InverseGaussian` uses it. Fixed in full for a distribution that gives both: checked as `scirs2_stats_fix::traits::ContinuousDistribution::ppf (the default)` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 232 points of `rv_continuous_ppf`
pass (215 failed), worst 7.4e-16 (tolerance 1e-13). With the cdf alone, quantiles far in the upper half stay as inaccurate as 1 - cdf is, and p = 0 and 1 give infinity.

Off-grid (scratch scan, seed 13022): 500 probabilities from 1e-300 to 1 - 1e-15 for the dataset's four distributions, a third of them in units from 1e-30 to 1e30: the release is wrong at 448, the fix at none (worst 1.1e-15).

## Notes

- Root cause: `src/traits.rs`, lines 117 to 156. The search halves a bracket that starts at [-10, 10], whatever the scale, and returns the first midpoint with |cdf - p| < 1e-12, an absolute limit. After 100 halvings a bracket of 20 is still 1.6e-29 wide. p = 0, p = 1 and NaN
  are not treated apart, and the support is not known to the trait, so results can lie outside it.
- Checklist step 2 (part 110): `_mp_user_quantile` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`: the distribution function, written in other words (tanh, powers), gives p back to 90 digits.
- On `rv_continuous_ppf` 215 of 232 points fail (`RV_CONTINUOUS_PPF` in `crates/check-scirs2-stats/src/expected.rs`); SciPy fails 75. The dataset holds exponential, Kumaraswamy, logistic and Pareto distributions.
- Off-grid (scratch scans, not committed, rule 6; Rust `StdRng`, seed 11020, 500 probabilities per distribution and range): for p between 1e-300 and 1e-12 all are wrong; for p between 1e-3 and 0.49 and scale 1, 496 (exponential), 478 (Kumaraswamy), 494 (logistic) and 367 (Pareto) are off by more than 1e-13 of the value.
- **Work-around:** write `ppf` for the distribution, from the inverse formula where there is one. statrs's default is right for ordinary p at scales near 1 (finding [117](117-statrs-continuous-inverse-cdf.md) for where it is not).
- Gap-map row `scipy.stats.rv_continuous`. Nothing was sent to the crate's authors.
