# 100: anofox-statistics kendall p-value has about 10 correct digits

- **Crate / version:** anofox-statistics 0.10.1 (`correlation::kendall`); the normal tail comes from statrs 0.18.0 (`Normal::sf`, through `erfc`)
- **Severity:** low (inaccuracy: relative error up to 1.0e-10)
- **Status:** draft (part 63b spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every p-value with |z| >= about 0.71 (|z| / sqrt 2 >= 0.5), relative error 4e-11 to 1.0e-10 against the normal-approximation p-value the crate documents (allowance 5.3e-13 = 4 x SciPy). tau-a, tau-b, tau-c and z are exact (worst 1.8e-16).

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::correlation::{kendall, KendallVariant};

fn main() {
    let x = [1.0, 2.0, 3.0, 4.0, 5.0];
    let y = [1.0, 2.0, 3.0, 5.0, 4.0];
    let r = kendall(&x, &y, KendallVariant::TauB).unwrap();
    // S = 8, var(S) = 50/3, z = 8/sqrt(50/3); exact normal-approximation
    // p = erfc(z/sqrt 2) = 0.0500435212487051 (mpmath, 50 and 100 digits)
    println!("tau_b = {:?}  z = {:?}  p = {:?}", r.estimate, r.statistic, r.p_value);
    let p_ref = 0.0500435212487051_f64;
    println!("p rel error = {:.3e}", (r.p_value - p_ref).abs() / p_ref);

    // constant y: tau is 0/0 (undefined); SciPy returns NaN
    let yc = [2.0; 5];
    let rc = kendall(&x, &yc, KendallVariant::TauB).unwrap();
    println!("constant y: tau_b = {:?}  z = {:?}  p = {:?}", rc.estimate, rc.statistic, rc.p_value);
}
```

Output:

```text
tau_b = 0.8  z = 1.9595917942265424  p = 0.050043521246457175
p rel error = 4.492e-11
constant y: tau_b = 0.0  z = 0.0  p = 1.0
```

## Expected

| Input | Crate p | mpmath (true value) | SciPy `kendalltau(method='asymptotic')` |
|---|---|---|---|
| x = 1..5, y = [1, 2, 3, 5, 4] (z = 1.9596) | 0.050043521246457175 | 0.0500435212487051 | 0.050043521248705106 |

mpmath: z = S / sqrt(var S) with SciPy's tie-corrected variance as a rational, then
erfc(|z| / sqrt 2) at 50 digits; the second route 2 * ncdf(-|z|) gives the same double, and both
agree at 100 digits.

## Notes

- Root cause: `src/correlation/kendall.rs:312` returns `2.0 * normal.sf(z_stat.abs())`;
  statrs 0.18.0 `Normal::sf` calls `erfc`, whose `erf_impl` carries mistyped interval constants.
  That is the bug of [finding 004](004-statrs-erfc.md) (statrs 0.19.1; 0.18.0 has the same code).
- Off-grid (scratch scan, seed 6312): 300 random data sets, n = 5..300, 30% with ties:
  268 of 300 p-values exceed the allowance (worst 9.99e-11); every case with |z| >= 0.745 fails
  and every case with |z| <= 0.70 passes.
- The crate always uses the normal approximation; SciPy uses the exact distribution for small
  samples without ties. Distance from SciPy's default p: 0.40 relative at n = 5, 0.17 at n = 8
  and 10, 0.065 at n = 20, 0.034 at n = 33. This is a documented difference, not counted.
- Constant y gives tau = 0, z = 0, p = 1 (`kendall.rs:78-79`, `:308-309`) where SciPy returns
  NaN; recorded as a convention difference, as for spearman in finding 088.
- Gap-map row `scipy.stats.kendalltau` (inaccurate).
