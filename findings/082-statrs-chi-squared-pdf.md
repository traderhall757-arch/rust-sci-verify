# 082: statrs ChiSquared::pdf (Gamma::pdf) is NaN, inf or 0 where the density is a finite number or 0

- **Crate / version:** statrs 0.19.1 (`ChiSquared::pdf`, which calls `Gamma::pdf`; `ln_pdf` is fine)
- **Severity:** high (silently wrong: 0 instead of 1.54e-281; NaN where the answer is 0)
- **Status:** draft (part 63 spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** shape k/2 in (1, 160] (k from about 2 to 320): NaN once `x^(k/2 - 1)`
  overflows while `exp(-x/2)` underflows (x >= about 6e4 for k = 7; true value 0); 0 where
  `exp(-x/2)` underflows but the product is a normal double (x above about 1490 for large k).
  Part 63 spot check: 119 points, df in {0.5, 1, 2, 7, 50, 1e4}; random scans below.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add statrs@=0.19.1
use statrs::distribution::{ChiSquared, Continuous};
fn main() {
    for (k, x) in [(7.0, 1500.0), (50.0, 1500.0), (7.0, 1e300), (50.0, 1e300)] {
        let d = ChiSquared::new(k).unwrap();
        println!("ChiSquared({k}).pdf({x:e}) = {:e}", d.pdf(x));
    }
}
```

Output: `0e0`, `0e0`, `NaN`, `NaN`.

## Expected

| Input (k, x) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (50, 1500) | 0 | 1.5377057138633344e-281 | 1.5377e-281 (error 4.6e-14) |
| (7, 1500) | 0 | 4.4076e-320 (subnormal) | 4.4e-320 |
| (7, 1e300) | NaN | 0 | 0 |
| (50, 1e300) | NaN | 0 | 0 |

mpmath: `gamma_pdf(k/2, x/2)/2` (the repository's `_mp_gamma_pdf`, tested for the
`gamma_*` datasets) and a log-space closed form agree at 50 and 100 digits.

## Notes

- Root cause: `src/distribution/gamma.rs:369` computes
  `rate.powf(shape) * x.powf(shape - 1.0) * (-rate * x).exp() / gamma(shape)` for
  1 < shape <= 160 (`chi_squared.rs:293` delegates to it): inf * 0 = NaN, and an
  underflowing `exp` loses a product that is representable. Combining the terms in logs
  (as `ln_pdf` does) avoids both.
- Off-grid (part 63 scratch scans, numpy `default_rng(63)`): df log-uniform in [0.1, 400],
  x = 10^U(0, 308), 1500 points: 661 NaN (df 4.37..320, x >= 5.9e4, true value 0);
  df U(0.1, 400), x U(1490, 3000), 300 points: 130 wrong (0 or NaN, df 18.6..318, true values
  up to 7.9e-163). Elsewhere the worst error was 5.4e-12 (df = 1e4).
- Gap-map row `scipy.stats.chi2.pdf` (`docs/gap-map/spot-checks.csv`).

- Part 63c (2026-12-11) checked `Gamma::pdf` itself (gap-map row `scipy.stats.gamma.pdf`):
  the same line also gives inf near the mode for shapes 144 to 160, for example
  `Gamma::new(150.0, 1.0).pdf(150.0)` = inf (true 0.03255540945683655) and
  `Gamma::new(160.0, 1.0).pdf(100.0)` = inf (true 1.2624539678625098e-08), because
  `x.powf(shape - 1.0)` overflows before the division by `gamma(shape)`. Other outputs of the
  same program: (150, 1000) NaN (true 1.332649512857283e-248), (100, 1000) 0 (true
  5.438942180826246e-294), (2.5, 1e300) NaN (true 0). Scan: Python `random.Random(63)`, 2000
  points, shape log-uniform in [1, 1e3], x log-uniform in [1e-2, 1e4]: 56 wrong (37 NaN, 8
  inf, 10 zero, 1 finite), all with 6.3 <= shape <= 158.8. Shape 1e10 loses 1.4e-5 in
  `ln_pdf` by cancellation, as SciPy does; that is not counted.
