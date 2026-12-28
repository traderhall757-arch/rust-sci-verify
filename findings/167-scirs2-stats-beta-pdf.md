# 167: scirs2-stats Beta::pdf loses digits as a shape grows, all of them from about 1e14

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::Beta::pdf`; without default features)
- **Severity:** high (silently wrong: 5.2e-5 off at a = 100, b = 1e10, 100% and more from about 1e14); for shapes up to 1e5 only an inaccuracy of at most 7e-10
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** every x with m = max(a, b) from about 100, with an error of roughly m log(m) 2^-53: up to 2.1e-12 for m up to 1e3, 3.2e-10 up to 1e5, 4.3e-8 up to 1e7, 5.0e-6 up to 1e9, 7e-4 up to 1e11, 6.5% up to 1e13 and any value above 1e14.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::Beta;
fn main() {
    for (a, b, x) in [(1000.0, 1000.0, 0.5), (1000.0, 1.0, 1.0), (1e5, 1e5, 0.5), (1.0, 1e5, 0.0)] {
        println!("Beta({a:e}, {b:e}).pdf({x}) = {:e}", Beta::new(a, b, 0.0, 1.0).unwrap().pdf(x));
    }
}
```

Output:

```text
Beta(1e3, 1e3).pdf(0.5) = 3.5678022291701694e1
Beta(1e3, 1e0).pdf(1) = 1.000000000000085e3
Beta(1e5, 1e5).pdf(0.5) = 3.568243774250893e2
Beta(1e0, 1e5).pdf(0) = 9.999999999225316e4
```

## Expected

| Input (a, b, x) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (1e3, 1e3, 0.5) | 35.678022291701694 | 35.67802229170864 | 35.678022291708636 |
| (1e3, 1, 1) | 1000.000000000085 | 1000 | 1000 |
| (1e5, 1e5, 0.5) | 356.8243774250893 | 356.82437719980396 | 356.8243771998043 |
| (1, 1e5, 0) | 99999.99999225316 | 100000 | 99999.99999999999 |

SciPy 1.18.1 and mpmath's second route (finding 164) agree with the first at every row.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). `pdf` is c D(a, c x) D(b, c y) / D(c, c) with c = a + b, y = 1 - x and D the
density of the gamma distribution from scirs2-core, in which the large logarithms cancel, corrected for the rounding of c x and c y. Fixed in full: checked as `scirs2_stats_fix::distributions::beta::Beta::pdf`
([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 1,985 points of `beta_pdf` pass (350 failed), worst 3.6e-14 (tolerance 2e-13).

Off-grid (scratch scan, seed 13022): 500 densities with shapes from 0.01 to 1e5: the release is wrong at 176, the fix at none (worst 1.2e-15).

## Notes

- Root cause: `src/distributions/beta.rs:573-575` (`ln_beta_fn`) is `ln_gamma(a) + ln_gamma(b) -
  ln_gamma(a + b)`, three rounded numbers of size m log(m) whose sum is about log(m); `pdf` puts
  it through `exp`. The same pattern as statrs (finding 164).
- On `beta_pdf` (1,985 points, tolerance 2e-13) 350 points fail: 95 with m = 1e3 (worst 1.2e-12),
  129 with m = 1e5 (6.4e-10) and 126 with m = 1e10 (5.2e-5, all above 1e-6); list `BETA_PDF` in
  `crates/check-scirs2-stats/src/expected.rs`. Every point with both shapes up to 100 passes.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9508, a, b = 10^U(-1, 5), x within 6 standard deviations: 1,032 of 1,500
  fail, none with both shapes below 100 and none by more than 1e-6. Seed 9515, a, b =
  10^U(5, 16), within 5: all 600 fail, 523 by more than 1e-6, worst a factor of 1e51.
- Nothing was sent to the crate's authors.
