# 168: scirs2-stats Gamma::pdf panics where x / shape underflows to 0

- **Crate / version:** scirs2-stats 0.6.6 (`distributions::Gamma::pdf`, through scirs2-core 0.6.6; without default features)
- **Severity:** medium (a panic in debug builds, where the answer is 0; release builds are right)
- **Status:** approved (Claude, checklist complete, 2026-12-23)
- **Affected inputs:** shapes from 10 up with a positive x / scale so small that x / shape rounds to 0, that is x below about 2.5e-324 times the shape: only x = 5e-324 at shape 10, up to 1.7e-318 at shape 7e5 and 2.5e-309 at shape 1e15.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::distributions::Gamma;
fn main() {
    for (a, x) in [(5.0, 5e-324), (10.0, 1e-310), (10.0, 5e-324)] {
        println!("Gamma({a}).pdf({x:e}) = {:e}", Gamma::new(a, 1.0, 0.0).unwrap().pdf(x));
    }
}
```

Output of `cargo run`:

```text
Gamma(5).pdf(5e-324) = 0e0
Gamma(10).pdf(1e-310) = 0e0
thread 'main' panicked at scirs2-core-0.6.6/src/numeric/gammainc.rs:989:35:
attempt to negate with overflow
```

With overflow checks off (`-C overflow-checks=off`, the default of release builds) the last
line is `Gamma(10).pdf(5e-324) = 0e0`, which is right.

## Expected

| Input (shape, x) | Crate | mpmath (true value) | SciPy |
|---|---|---|---|
| (10, 5e-324) | panic | 0 (4.8e-2916 before rounding) | 0 |
| (1e15, 1e-310) | panic | 0 | 0 |

## Fix

Milestone 14, part 130 (2026-12-27): [the fourth scirs2-stats patch](../fixes/scirs2-stats/0004-Fix-the-beta-chi-square-and-Student-s-t-densities-ta.patch), held, not submitted (rule 8). `src/incomplete_gamma.rs` answers for x / shape = 0
before scirs2-core divides 0 by 0: the density and the lower tail are 0 there, and the upper tail 1. `cdf` and `sf` had the same panic, and so had the chi-square distribution. Fixed in full: checked as `scirs2_stats_fix::distributions::gamma::Gamma::pdf` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 1,162
points of `gamma_pdf` pass (19 failed), worst 7.3e-14 (tolerance 2e-13). The scirs2-stats patch leaves the routine in scirs2-core as it is, so that its other callers still panic.

For them, part 131 (2026-12-29) fixes `ln_gamma_prefix_dd` itself, in [the scirs2-core patch](../fixes/scirs2-core/0001-Fix-the-gamma-quantiles-of-subnormal-probabilities-a.patch), held too: where z / a rounds to 0 it forms ln z and ln a. `gammainc`, `gammaincc`, `chi2_cdf`, `chi2_sf` and `standard_density` of scirs2-core, and scirs2-special's `gammainc` and `gammaincc`, which are the same functions, had the panic
(`gammainc(10.0, 5e-324)`). A test in the patch covers it, which `scripts/check_fixes.py` runs in a debug build. Not in `scirs2-core-fix`, because one line of 500 changes; with the whole file copied, every point of `gamma_pdf`, `gamma_cdf`, `gamma_sf`, `gammainc` and `gammainc_large` passed in a debug build.

Off-grid (scratch scan, seed 13022): 1,000 densities with shapes from 0.001 to 1e4, half of them at x below 1e-280: none is wrong (worst 1.3e-13; release builds are right too).

## Notes

- Root cause: `scirs2-core/src/numeric/gammainc.rs:988-989` (`ln_gamma_prefix_dd`, used for shapes
  from 10 up, `STIRLING_SHAPE_MIN`) computes `(z / a).log2().round()`, which is -inf when the
  quotient underflows, and negates it after `as i32`: `-(i32::MIN)` overflows. The guard for this
  case (`j.abs() < 4096.0`) comes one line later.
- Everywhere else on the dataset the function is right, to within 2e-13 at shapes up to 1e15,
  where statrs has no correct digit left (finding 162).
- On `gamma_pdf` (1,162 points) 19 points fail, all by this panic: x = 5e-324 for the 18 shapes from
  10 up and x = 1e-310 for shape 1e15; list `GAMMA_PDF` in
  `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; Python `random.Random(seed)`, reference the dataset's mpmath route at 50 digits, judged with the dataset's tolerance and the repository's error metric): seed 9512, shape = 10^U(-2, 6), x = 10^U(-323.3, -300): 131 of 1,500 panic,
  every one with shape from 19 and x up to 1.7e-318; 2 more points are off by 2.05e-13, just past
  the tolerance, at densities near 1e-172. Seed 9511, shape = 10^U(-1, 10), x within 8 standard
  deviations: all 1,500 pass.
- Nothing was sent to the crate's authors.
