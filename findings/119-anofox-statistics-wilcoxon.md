# 119: anofox-statistics wilcoxon_signed_rank normal-approximation p-value has about 10 digits

- **Crate / version:** anofox-statistics 0.10.1 (`wilcoxon_signed_rank` with `exact = false`; uses statrs 0.18.0)
- **Severity:** low (inaccuracy: up to 1.0e-10 relative)
- **Status:** draft (part 63c spot check, 2026-12-11; checklist steps 1, 3, 4 and 5 done; step 2 waits: no dataset in this repository covers the function yet, so its mpmath route has no test in `reference/tests/test_functions.py`)
- **Affected inputs:** every p-value from the normal approximation (101 of 200 scan datasets above 1e-13, none above 1e-6). The statistic and the exact p-value (counted, up to n = 300) are right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add anofox-statistics@=0.10.1
use anofox_statistics::{wilcoxon_signed_rank, Alternative};
fn main() {
    // 20 positive differences, normal approximation (exact = false, no continuity correction):
    // V = 210, E = 105, sd = sqrt(717.5), z = 105 / sqrt(717.5)
    let x: Vec<f64> = (0..20).map(|i| i as f64 + 0.5).collect();
    let y = vec![0.0; 20];
    let r = wilcoxon_signed_rank(&x, &y, Alternative::TwoSided, false, false, None, None).unwrap();
    println!("V = {:?}, p = {:?}", r.statistic, r.p_value);
}
```

Output:

```text
V = 210.0, p = 8.857457688576418e-5
```

## Expected

| Input (20 positive differences, two-sided, no continuity correction) | Crate | mpmath (true value) | SciPy `wilcoxon(method='asymptotic')` |
|---|---|---|---|
| V | 210 | 210 | (statistic min(W+, W-) = 0) |
| p = erfc(z / sqrt 2), z = 105 / sqrt(717.5) | 8.857457688576418e-5 | 8.857457687863546e-5 | 8.857457687863547e-5 |

mpmath: erfc at 50 and 100 digits, and 2 (1 - ncdf(z)) agree. SciPy's default for this
sample is the exact distribution (p = 1.9073486328125e-06); the crate documents the normal
approximation when `exact = false`.

## Notes

- Root cause: anofox `wilcoxon.rs:30` takes the tail from statrs 0.18.0 `Normal::sf`, which
  calls `erf::erfc`; its per-interval offsets are 10-digit decimals (for example 0.3440242112
  where the fit expects 0.3440242111682892), so erfc has about 10 correct digits. This is the
  statrs `erfc` problem of finding 004 (statrs 0.19.1 has the same constants); finding 100 is
  the same cause in anofox `kendall`.
- Off-grid (part 63c scratch scan): Python `random.Random(63)`, 200 datasets, n from 10 to
  2000, Gaussian differences rounded to 1e-3 (ties occur), random alternative and continuity
  correction, `exact = false`: median error 5.3e-13, worst 1.0e-10; 101 above 1e-13, none
  above 1e-6.
- Conventions (not counted): the crate's statistic is W+ (SciPy's two-sided statistic is
  min(W+, W-)), and with zeros the crate stays exact where SciPy switches to the normal
  approximation.
- Gap-map row `scipy.stats.wilcoxon` (`docs/gap-map/spot-checks.csv`).
