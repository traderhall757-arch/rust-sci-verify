# 217: cdflib returns 0 for beta and F tails as large as 1e-262, and for subnormal normal and gamma tails

- **Crate / version:** cdflib 0.4.4 (`Beta::cdf`, `FisherSnedecor::ccdf`; `Normal::cdf`, `Normal::ccdf`, `Gamma::cdf`, `ChiSquared::cdf`)
- **Severity:** high (silently wrong: 0 instead of 3.1e-262, 6.6e-6 off at 1.2e-257); low for `Normal`, `Gamma` and `ChiSquared`, which lose subnormal answers only
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** beta and F tails below about 1e-255 where one parameter is large (thousands) and the other between about 15 and 40: some are 0, some have 3 to 6 correct digits, others are right. Normal and gamma tails below the
  smallest normal double, 2.2e-308.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add cdflib@=0.4.4
use cdflib::traits::ContinuousCdf;
use cdflib::{Beta, FisherSnedecor, Gamma, Normal};

fn main() {
    let z = Normal::new(0.0, 1.0);
    println!("Normal.cdf(-37.5) = {:e}", z.cdf(-37.5));
    println!("Normal.cdf(-37.75) = {:e}", z.cdf(-37.75));
    println!("Gamma(50).cdf(1e-5) = {:e}", Gamma::new(50.0, 1.0).cdf(1e-5));
    for x in [0.93, 0.92, 0.917, 0.9158] {
        println!("Beta(8500, 38.5).cdf({x}) = {:e}", Beta::new(8500.0, 38.5).cdf(x));
    }
    for x in [40.0, 45.0, 47.5] {
        println!("F(33, 66000).ccdf({x}) = {:e}", FisherSnedecor::new(33.0, 66000.0).ccdf(x));
    }
}
```

Output:

```text
Normal.cdf(-37.5) = 4.605353009581955e-308
Normal.cdf(-37.75) = 0e0
Gamma(50).cdf(1e-5) = 0e0
Beta(8500, 38.5).cdf(0.93) = 1.9286835647977648e-208
Beta(8500, 38.5).cdf(0.92) = 3.530381421185907e-246
Beta(8500, 38.5).cdf(0.917) = 1.228262074803614e-257
Beta(8500, 38.5).cdf(0.9158) = 0e0
F(33, 66000).ccdf(40) = 1.1502179033318575e-253
F(33, 66000).ccdf(45) = 5.6523361377914986e-288
F(33, 66000).ccdf(47.5) = 0e0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| Beta(8500, 38.5).cdf(0.92) | 3.530381421185907e-246 | 3.5303814211861745e-246 | 3.5303814211860606e-246 |
| Beta(8500, 38.5).cdf(0.917) | 1.228262074803614e-257 | 1.2282538959878912e-257 | 1.2282620748036136e-257 (also wrong) |
| Beta(8500, 38.5).cdf(0.9158) | 0 | 3.0817568142868115e-262 | 0 (also wrong) |
| F(33, 66000).ccdf(40) | 1.1502179033318575e-253 | 1.1502179033318375e-253 | 1.15021790333183e-253 |
| F(33, 66000).ccdf(45) | 5.6523361377914986e-288 | 5.652332777945074e-288 | 5.652307656950743e-288 (also wrong) |
| F(33, 66000).ccdf(47.5) | 0 | 3.960388372328922e-305 | 0 (also wrong) |
| Normal.cdf(-37.5) | 4.605353009581955e-308 | 4.605353009581955e-308 | 4.605353009581954e-308 |
| Normal.cdf(-37.75) | 0 | 3.760960994665e-312 | 0 (also wrong) |
| Gamma(50).cdf(1e-5) | 0 | 3.28791718e-315 | 0 (also wrong) |

Where SciPy is wrong too, the second route is `mpmath.betainc(a, b, 0, x, regularized=True)`, `mpmath.ncdf` and `mpmath.gammainc(a, 0, x, regularized=True)`: all give the same doubles as the dataset's route.

## Fix

Part 132 (2027-01-02), in [the cdflib patch](../fixes/cdflib/0001-Compute-the-quantiles-to-full-precision-and-keep-the.patch), held, not submitted (rule 8), copied in `crates/cdflib-fix`. Beta and F tails below 1e-200 come from the integral of finding [216](216-cdflib-cdf-large-parameters.md), which has no factors that underflow on the way. The normal tail below the smallest normal double is that of a gamma variable with shape 1/2, and gamma tails keep the digits that a subnormal number holds. All points of `norm_cdf`, `norm_sf`, `gamma_cdf`, `beta_cdf` and `f_sf` pass ([reports/cdflib-fix-0.1.0.md](../reports/cdflib-fix-0.1.0.md); worst 3.7e-13, for F).

Off the grid (scratch scans, not committed; Python `random.Random(seed)`, reference the dataset's mpmath route, judged with the dataset's tolerance): seeds 13401, 13412 (the normal distribution), 13415 and 13416, the release is wrong at 476 of 36,828 normal tails; the fix at none. Where dfd + dfn x overflows, or a share of it underflows, an F tail is the first term of its series (finding [215](215-cdflib-students-t-cdf-overflow.md)); a gamma tail is too, where shape times z underflows. One limit stays and is documented in the patch: the gamma tail is 0 where rate times x underflows.

## Notes

- Root cause for beta and F: `src/special/beta.rs`, `beta_up` (lines 763-832) and `beta_grat` (1017-1094), the pair that `beta_inc` uses for a small b and a large a. Their scale factors (`r`, `u`, and exp(-mu) with mu near the exponent limit) underflow or become subnormal although the finished sum is a normal double. `beta_grat` reports the case u = 0 as an error, which `beta_inc` ignores (lines 1623-1668), so what is left is 0 or the few digits a subnormal number holds.
- Root cause for `Normal`: `src/special/normal.rs:175-179`, `cumnor` sets every result below `f64::MIN_POSITIVE` to 0 on purpose (a comment further down says so; the public documentation of `Normal::cdf` does not). For `Gamma`: the same limit on the exponent of its prefactor.
- Checklist step 2: the cdf and sf routes in `reference/rsv_reference/functions.py` are tested in `reference/tests/test_functions.py` against `mpmath.betainc`, `mpmath.ncdf`, `mpmath.gammainc`, the series in both tails and closed forms.
- Failing points: 3 of 441 on `norm_cdf` and on `norm_sf`, 1 of 538 on `gamma_cdf` (for `Gamma` and for `ChiSquared`); lists `NORMAL_CDF`, `NORMAL_CCDF` and `GAMMA_CDF` in `crates/check-cdflib/src/expected.rs`. **The beta and F datasets have no such point**: `Beta::cdf` and `ccdf` pass all 1,895 points and `FisherSnedecor::cdf` and `ccdf` all 1,999, so that part rests on the scans and the table above.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 and 100 digits, judged with the dataset's tolerance): seed 10236, 120 beta tails below 1e-298: 14 fail, 7 of them 0. Seed 10240, 600 beta tails between 1e-300 and 1e-50: 6 fail, two of them 0 instead of 1.1e-274 and 4.6e-295. Seed 10235, 120 F tails from 1e-311 to 1e-298: 18 fail, 8 of them 0. Seed 10239, 600 F tails from 1e-300 to 1e-50: 2 fail, by up to 0.18% (at 7.4e-269). Seeds 10216 and 10223, 400 ordinary points each: F 2 (both tails of 1.5e-306 and below), beta none. Seed 10212, 300 normal points with x from -37.4 to -38.6: 198 fail, all from -37.5276 on. Seed 10211, 300 gamma tails near 1e-308: 137 fail, the largest lost answer 7.4e-309. A search over a from 300 to 9,000 and b from 16.5 to 38.5 found the largest answer returned as 0: 3.9e-262 at (8850, 38.5, 0.91901).
- xsf (`betainc`, `fdtrc`, `ndtr`) is right in all of these scans but for one beta tail of seed 10240, 6.1e-13 off (tolerance 5e-13).
- Gap-map rows `scipy.stats.beta.cdf`, `f.sf`, `norm.cdf`, `norm.sf` and `chi2.cdf`; cdflib is not listed there as a match, checked because the crate is already in the build.
- Nothing was sent to the crate's authors.
