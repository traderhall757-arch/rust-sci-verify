# 117: statrs ContinuousCDF::inverse_cdf (default) cannot go below about 1e-30 and hangs for p > 1

- **Crate / version:** statrs 0.19.1 (the default `ContinuousCDF::inverse_cdf` and `try_inverse_cdf`, used by any distribution that does not override them)
- **Severity:** high (silently wrong: 7.9e-31 instead of 5e-301, off by a factor up to 1e277; an endless loop)
- **Status:** approved (Claude, checklist complete, 2026-12-24). Fixed in `crates/statrs-fix` by [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch) (part 126, 2026-12-26; section "Fix"). Held: nothing goes upstream without the owner's approval.
- **Affected inputs:** every p whose quantile is below about 1.4e-27 when the support starts at 0 (Exp(2): p below about 2.9e-27; Kumaraswamy(2, 5): p below about 6.5e-54), so also ordinary p for a distribution in very small units (below about 1e-17 some digits are lost, at 1e-100 all); p > 1 with an infinite upper end loops for ever; p < 0 or NaN returns a finite value from `try_inverse_cdf`.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::ContinuousCDF;
use statrs::statistics::{Max, Min};
// A user distribution: exponential with rate 2, cdf and sf supplied; inverse_cdf is the trait default.
struct Exp2;
impl Min<f64> for Exp2 { fn min(&self) -> f64 { 0.0 } }
impl Max<f64> for Exp2 { fn max(&self) -> f64 { f64::INFINITY } }
impl ContinuousCDF<f64, f64> for Exp2 {
    fn cdf(&self, x: f64) -> f64 { if x <= 0.0 { 0.0 } else { -(-2.0 * x).exp_m1() } }
    fn sf(&self, x: f64) -> f64 { if x <= 0.0 { 1.0 } else { (-2.0 * x).exp() } }
}
fn main() {
    for p in [1e-20, 1e-30, 1e-100, 1e-300] {
        println!("inverse_cdf({p:e}) = {:?}  (true -ln(1-p)/2 = {:e})", Exp2.inverse_cdf(p), p / 2.0);
    }
    println!("try_inverse_cdf(-0.1) = {:?}", Exp2.try_inverse_cdf(-0.1));
    println!("try_inverse_cdf(NaN) = {:?}", Exp2.try_inverse_cdf(f64::NAN));
    println!("calling inverse_cdf(1.5) ...");
    let t = std::time::Instant::now();
    let h = std::thread::spawn(|| Exp2.inverse_cdf(1.5));
    std::thread::sleep(std::time::Duration::from_secs(5));
    println!("finished after 5 s: {}  (elapsed {:?})", h.is_finished(), t.elapsed());
    std::process::exit(0);
}
```

Output:

```text
inverse_cdf(1e-20) = 4.999999999888655e-21  (true -ln(1-p)/2 = 5e-21)
inverse_cdf(1e-30) = 7.888609052210118e-31  (true -ln(1-p)/2 = 5e-31)
inverse_cdf(1e-100) = 7.888609052210118e-31  (true -ln(1-p)/2 = 5e-101)
inverse_cdf(1e-300) = 7.888609052210118e-31  (true -ln(1-p)/2 = 5e-301)
try_inverse_cdf(-0.1) = Ok(7.888609052210118e-31)
try_inverse_cdf(NaN) = Ok(1.999999999999993)
calling inverse_cdf(1.5) ...
finished after 5 s: false  (elapsed 5.00018193s)
```

## Expected

| Input (exponential, rate 2) | Crate | mpmath (true value) | SciPy generic `rv_continuous.ppf` |
|---|---|---|---|
| p = 1e-30 | 7.888609052210118e-31 | 5e-31 | relative error 1 (brentq xtol 1e-14 absolute) |
| p = 1e-300 | 7.888609052210118e-31 | 5e-301 | relative error 1 |
| p = 1.5 | no result (endless loop) | undefined | NaN |
| p = -0.1, `try_inverse_cdf` | Ok(7.9e-31) | undefined (an error) | NaN |

mpmath: -log1p(-p)/2 at 50 and 100 digits; the series p/2 + p^2/4 gives the same doubles.
SciPy's generic quantile is also wrong at these p (its absolute tolerance); mpmath decides.

## Fix

Part 126 (2026-12-26), part 11 of [the combined statrs patch](../fixes/statrs/0001-Fix-wrong-answers-in-special-functions-distributions.patch). The default bisects in the logarithm of x until its ends are within a factor of 4, then in x, until no number lies between them (`internal::real_quantile`), so small quantiles and small units are found. A p outside [0, 1] or NaN is refused: `inverse_cdf` panics, like statrs's other quantiles, and `try_inverse_cdf` returns `InverseCdfError::ArgumentOutOfRange`, now also for the distributions whose `inverse_cdf` panics. No signature changes, so question 16's rule was not needed.

- **On the data:** all 93 points of `rv_continuous_ppf` pass, worst 7.4e-16.
- **Off the grid** (seed 12604, 34,930 inputs (random p and units of a user's exponential and Kumaraswamy distribution)): 17,140 wrong before, none now, worst 7.9e-16.
- **Speed:** 0.96 to 1.04 us a call instead of 0.73. An override of `inverse_cdf` in a user's own type is not touched.

## Notes

- Root cause (`src/distribution/mod.rs`): line 174 sets `low = self.min()` = 0; the bisection
  at line 200 stops after 100 halvings and its relative stop test (215) can never hold while
  `low` = 0, so the result is the midpoint of [0, bracket x 2^-100]. Lines 184-186
  (`while self.cdf(high) < p { high = high + high }`) never end for p > 1 when the upper end
  is infinite. `try_inverse_cdf` (230-231) returns `Ok(inverse_cdf(p))` without the range check,
  although `InverseCdfError::ArgumentOutOfRange` exists.
- Off-grid (part 63c scratch scan): Python `random.Random(63)`, 200 p log-uniform in
  [1e-300, 1e-10]: Exp(2) 189 fail by more than 1e-6 (largest failing p 2.9e-27, quantile
  1.4e-27); Kumaraswamy(2, 5) 179 fail (largest failing p 6.5e-54, quantile 1.1e-27).
- Checklist step 2 (part 110): `_mp_user_quantile` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`:
  the distribution function, written in other words, gives p back to 90 digits.
- On `rv_continuous_ppf` 93 of 232 points fail (`RV_CONTINUOUS_PPF` in `crates/check-statrs/src/expected.rs`): small p, small units, and p outside [0, 1] or NaN; p > 1 is run with a time limit.
  With scale 1 and p between 1e-5 and 1 - 2^-50 the default is right. SciPy fails 75 points.
- Small units (part 110, found by the dataset; `Exponential(unit)` is the distribution above in other units, its median is 0.3466 units): 100 halvings of a bracket that starts at 2 end at
  7.9e-31, so unit 1e-10 gives 3.465735902799732e-11 (right), 1e-20 gives 3.465735902471089e-21 (off by 9.5e-11) and 1e-100 gives 7.888609052210118e-31 for 3.4657359027997266e-101.
- Off-grid (part 110 scratch scan, Rust `StdRng`, seed 11020, 500 p for each distribution and range): p between 1e-300 and 1e-12: 489 (exponential) and 457 (Kumaraswamy) wrong; p between 1e-3 and 0.49 at scale 1: none.
- The check used a user's own distribution (exponential and Kumaraswamy with only `cdf`, or
  `cdf` and `sf`, supplied), the `rv_continuous` use case.
- Gap-map row `scipy.stats.rv_continuous` (`docs/gap-map/spot-checks.csv`). scirs2-stats's default is worse (finding [246](246-scirs2-stats-default-ppf.md)). Nothing was sent to the crate's authors.
