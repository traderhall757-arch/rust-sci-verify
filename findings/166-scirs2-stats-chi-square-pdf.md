# 166: scirs2-stats ChiSquare::pdf is 0 at x = 0 for df up to 2 and loses digits as df grows

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::ChiSquare::pdf`; without default features)
- **Severity:** high (silently wrong: 0 instead of 0.5 at df = 2, x = 0; 2e-5 off at df = 1e10 and 150 times too large at df = 1e15)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** x = 0 with df at most 2: the density is 1/2 at df = 2 and infinite below, the crate gives 0. And every x for df from about 270, with an error of roughly df log(df) 2^-54: up to 1.5e-11 for df up to 1e4, 2.9e-9 to 1e6, 1.7e-7 to 1e8, 3.2e-5 to 1e10, 0.5% to 1e12, 21% to 1e14 and any value beyond.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::ChiSquare;
fn main() {
    for (df, x) in [(2.0, 0.0), (1.0, 0.0), (500.0, 500.0), (1e4, 1e4), (1e6, 1e6)] {
        println!("ChiSquare({df:e}).pdf({x:e}) = {:e}", ChiSquare::new(df, 0.0, 1.0).unwrap().pdf(x));
    }
}
```

Output:

```text
ChiSquare(2e0).pdf(0e0) = 0e0
ChiSquare(1e0).pdf(0e0) = 0e0
ChiSquare(5e2).pdf(5e2) = 1.261145809226645e-2
ChiSquare(1e4).pdf(1e4) = 2.820900902326643e-3
ChiSquare(1e6).pdf(1e6) = 2.820947446848882e-4
```

## Expected

| Input (df, x) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (2, 0) | 0 | 0.5 | 0.5 |
| (1, 0) | 0 | infinite (tagged pole) | inf |
| (500, 500) | 0.01261145809226645 | 0.01261145809226507 | 0.012611458092262507 |
| (1e4, 1e4) | 0.002820900902326643 | 0.002820900902332011 | 0.0028209009023369056 (also wrong) |
| (1e6, 1e6) | 2.820947446848882e-4 | 2.820947447580834e-4 | 2.820947445535276e-4 (also wrong) |

At (2, 0) the density e^(-x/2) / 2 is 1/2. Where SciPy 1.18.1 is also wrong, the second
opinion is the direct product with mpmath's gamma function at 80 digits, tested at every grid
point.

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). `pdf` is half the density of the gamma distribution,
from scirs2-core's `standard_density`, with its limit at 0. Fixed in full: checked as `scirs2_stats_fix::distributions::chi_square::ChiSquare::pdf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 1,032 points of `chi2_pdf` pass (95 failed),
worst 7.3e-14 (tolerance 2e-13). The release's own test `test_chi_square_pdf` expected the density 0 at x = 0 for two degrees of freedom, although its comment says 1/2; the patch corrects it.

Off-grid (scratch scan, seed 13022): 1,000 densities with 0.01 to 1e5 degrees of freedom and x down to 1e-320: the release is wrong at 39, the fix at none (worst 1.1e-13).

## Notes

- Root cause: `src/distributions/chi_square.rs` returns 0 for every `x_std <= 0`, 0 itself included
  (the comment says the distribution is defined for x > 0 only; SciPy, statrs and the crate's own
  `Gamma::pdf` give the limit at 0). The lost digits come from the sum of four logarithms of size
  df log(df) / 2 that nearly cancel, as in finding 162. The crate's own `Gamma::pdf` avoids this:
  with shape df / 2 at x / 2, half its value is right at all these points (but not at
  x = 5e-324, whose half is 0).
- On `chi2_pdf` (1,032 points, tolerance 2e-13) 95 points fail: 6 at x = 0 and 89 with df from 288
  up, 22 of those by more than 1e-6; list `CHI2_PDF` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9510, df = 10^U(-1, 6), x within 8 standard deviations: 671 of 1,500
  fail, none with df below 270, none by more than 1e-6. Seed 9516, df = 10^U(6, 16), within 5: all
  600 fail, 398 by more than 1e-6, worst a factor of 2e12.
- Nothing was sent to the crate's authors.
