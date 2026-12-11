# 122: anofox-statistics ptukey and qtukey are far less accurate than documented

- **Crate / version:** anofox-statistics 0.10.1 (`ptukey`, `qtukey`)
- **Severity:** high (upper-tail probabilities off by a factor of 5,000 and more; quantiles 17% off)
- **Status:** draft (part 63d spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** ptukey: all inputs lose accuracy (absolute errors 1e-7 to 2e-5 in the bulk for small df); the upper tail is computed as 1 - lower, so small upper-tail probabilities have no correct digits. qtukey: its documented 1e-4 stopping rule, plus the ptukey errors, gives quantiles up to 17% off (k = 20, df = 2, p = 0.99).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{ptukey, qtukey};
fn main() {
    // Upper tail P(Q > q) for nmeans k, df, nranges = 1.
    // k = 2 is exact: P(Q > q) = P(|T_df| > q/sqrt(2)); at q = 1.1547, df = 2 it is 0.50000017484382131.
    println!("ptukey(1.1547, 2, 2, upper)   = {:?}", ptukey(1.1547, 2.0, 2.0, 1.0, false));
    println!("ptukey(16.7688, 20, 2, upper) = {:?}", ptukey(16.7688, 20.0, 2.0, 1.0, false));
    println!("ptukey(302.99, 3, 5, upper)   = {:?}", ptukey(302.99, 3.0, 5.0, 1.0, false));
    println!("ptukey(100, 2, 100, upper)    = {:?}", ptukey(100.0, 2.0, 100.0, 1.0, false));
    println!("qtukey(0.95, 20, 2, lower)    = {:?}", qtukey(0.95, 20.0, 2.0, 1.0, true));
    println!("qtukey(0.5, 2, 2, lower)      = {:?}", qtukey(0.5, 2.0, 2.0, 1.0, true));
}
```

Output:

```text
ptukey(1.1547, 2, 2, upper)   = 0.4999851646467479
ptukey(16.7688, 20, 2, upper) = 0.05007938904952547
ptukey(302.99, 3, 5, upper)   = 5.137385759024227e-7
ptukey(100, 2, 100, upper)    = 1.215407774424193e-10
qtukey(0.95, 20, 2, lower)    = 16.783124160884668
qtukey(0.5, 2, 2, lower)      = 1.1546543213894966
```

## Expected

| Call | Crate | mpmath (true value) | SciPy 1.18.1 |
|---|---|---|---|
| ptukey(1.1547, 2, 2, upper) | 0.4999851646467479 | 0.50000017484382131 | 0.5000001748438213 |
| ptukey(16.7688, 20, 2, upper) | 0.05007938904952547 | 0.049999930251253291 | 0.0499999302512536 |
| ptukey(302.99, 3, 5, upper) | 5.137385759024227e-7 | 1.0000113028022460e-10 | 1.0000078543015434e-10 |
| ptukey(100, 2, 100, upper) | 1.215407774424193e-10 | 3.3617120379728955e-87 | 0.0 |
| qtukey(0.95, 20, 2) | 16.783124160884668 | 16.768787951052416 | 16.76878795105245 |
| qtukey(0.5, 2, 2) | 1.1546543213894966 | 1.1547005383792515 | 1.154700538379252 |
| qtukey(0.99, 20, 2) | 44.526266252826744 | 37.943462287636795 | 37.943462287637324 |

mpmath: the studentized-range cdf and sf as a double integral (the range of k normals,
integrated against the scaled chi density of the df), at 20 and 30 digits, which agree to
1e-11 or better relative; the sf is computed directly, without 1 - cdf. For k = 2 the sf is
also P(|T_df| > q / sqrt 2) in closed form (0.50000017484382131 in the first row). Quantiles
by `mpmath.findroot` on the cdf.

## Notes

- Root cause: `src/posthoc/tukey_dist.rs:107-187` is a port of R's AS 190 algorithm
  (Gauss-Legendre over a fixed range); its documentation (lines 195-197) promises "about
  1e-14 absolute in the lower tail", but the k = 2 closed form shows 1.5e-5 absolute at df = 2.
  The upper tail is `1 - lower` (as the documentation says), so it cannot represent tails below
  about 1e-14 and has no correct digits below the lower tail's error. `qtukey` (line 256)
  stops its secant iteration when iterates differ by `EPS = 0.0001` (line 257), as R does.
- Off-grid (part 63d scratch scans, seed 66): k = 2 against the closed form, 400 points with df
  log-uniform in [2, 1000] and sf uniform in [0.001, 0.999]: 400 above 1e-14 absolute, 103 above
  1e-10, 14 above 1e-6 (worst 2.1e-5 at df = 2.149); k = 3..20 against SciPy, 120 points: 74
  above 1e-10, worst 1.9e-7. Errors fall with df: worst 2.1e-5 for df in [2, 3), 6.9e-7 in
  [3, 5), 2.7e-8 in [5, 10), below 4e-9 from df 10.
- Gap-map rows `scipy.stats.studentized_range.ppf` and `scipy.stats.studentized_range.sf`
  (`docs/gap-map/spot-checks.csv`).
