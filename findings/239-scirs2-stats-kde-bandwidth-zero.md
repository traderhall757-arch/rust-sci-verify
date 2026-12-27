# 239: scirs2-stats KernelDensityEstimate takes 1 for a bandwidth of 0, and loses digits in long samples

- **Crate / version:** scirs2-stats 0.6.6 (`kde::KernelDensityEstimate`; without default features)
- **Severity:** high (silently wrong: a density for data that have none); low for the digits lost in long samples (at most 2e-12 for 300,000 values)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) A bandwidth that is 0, negative or NaN is replaced by 1 without a word, and `new` takes 1 for a constant sample, for which every rule of thumb gives 0. (2) Samples of about 10,000 values or more in which a few
  values repeat: 7e-13 off at 70,000. Everything else is right, at every size and however far from 0.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
use scirs2_stats::kde::{Kernel, KernelDensityEstimate};
fn main() {
    let x = [1.0, 2.0, 3.0];
    for h in [1.0, 0.0, -2.0, f64::NAN] {
        let kde = KernelDensityEstimate::with_bandwidth(&x, h, Kernel::Gaussian);
        println!("h {h:?}: {:?}, bandwidth {:?}", kde.evaluate(2.0), kde.bandwidth());
    }
    // A constant sample: no spread, so no rule of thumb gives a bandwidth.
    let kde = KernelDensityEstimate::new(&[5.0; 4], Kernel::Gaussian);
    println!("constant: {:?}, bandwidth {:?}", kde.evaluate(5.0), kde.bandwidth());
    // The same three values again and again: the density does not change.
    for repeats in [1, 1_000, 10_000, 100_000] {
        let kde = KernelDensityEstimate::with_bandwidth(&[0.0, 1.0, 10.0].repeat(repeats), 1.0, Kernel::Gaussian);
        println!("{repeats} times: {:?}", kde.evaluate(0.5));
    }
}
```

Output:

```text
h 1.0: 0.2942945764799065, bandwidth 1.0
h 0.0: 0.2942945764799065, bandwidth 1.0
h -2.0: 0.2942945764799065, bandwidth 1.0
h NaN: 0.2942945764799065, bandwidth 1.0
constant: 0.3989422804014327, bandwidth 1.0
1 times: 0.23471021784286636
1000 times: 0.23471021784287335
10000 times: 0.2347102178428136
100000 times: 0.234710217842438
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `gaussian_kde` |
|---|---|---|---|
| [1, 2, 3] at 2, h = 1 | 0.2942945764799065 | 0.29429457647990646 | 0.2942945764799065 |
| the same, h = 0 | 0.2942945764799065 | undefined (0 / 0) | no bandwidth of 0 |
| 5 four times, no bandwidth given | 0.3989422804014327 | undefined | LinAlgError |
| [0, 1, 10] 10,000 times at 0.5, h = 1 | 0.2347102178428136 | 0.23471021784286632 | 0.2347102178429095 |
| 100,000 times | 0.234710217842438 | 0.23471021784286632 | 0.2347102178434708 |

Repeating the sample changes no density, so the true value is that of three terms; the crate gives it, 0.23471021784286636, for the sample written once.

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). A bandwidth of 0 stays 0 and gives a density of NaN (0 / 0), a negative one or NaN gives NaN, and the
rules of thumb give 0 for data without spread. `KDE2D::new` is an error for such data, as `KDE2D::with_bandwidths` is. The terms are added with compensation. The standard deviation and the interquartile range in the rules no longer overflow, underflow or lose digits. Fixed in full: checked as `scirs2_stats_fix::kde` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 30 points of `gaussian_kde` (4 failed), all 18 of
`gaussian_kde_offset`, all 13 of `gaussian_kde_2d` and all 21 of `bandwidth_rules` (11 failed) pass, worst 8.9e-15 (tolerance 1e-13). Two tests of the release, `test_kde_single_point` and `test_kde_constant_data`, expected a density for data without spread; the patch corrects them.

Off-grid (scratch scan, seed 13041): 557 samples: the release has a wrong bandwidth at 142, the fix at none; no density with a given bandwidth is wrong in either.

## Notes

- Root cause of (1): `src/kde.rs:270`, `if bandwidth > 0.0 { bandwidth } else { 1.0 }`, and the rules `silverman_bandwidth` and `scott_bandwidth`, which return 1 for a sample without spread (lines 571 and 586). The documentation names the
  fallback only for an empty sample. `KDE2D::with_bandwidths` in the same file returns an error for such a bandwidth. A constant column in a table of data then gets a smooth bell curve of width 1 instead of an error.
  By the settled answer 6 (2026-12-24) a made-up result for constant data is high.
- Root cause of (2): the terms are added one after the other (`.sum()`), so the rounding errors of equal terms add up. SciPy does the same.
- Checklist step 2 (part 109): `_mp_gaussian_kde` in `reference/rsv_reference/functions.py` (exponents in exact fractions), tested in `reference/tests/test_functions.py` against a sum of normal densities, against total mass 1 and the sample's mean, and
  with a careful double evaluation. On `gaussian_kde` the crate fails 4 of 30 points (2 without a bandwidth, 2 repeated 10,000 times), on `gaussian_kde_offset` none of 18; lists `KDE_NO_BANDWIDTH` and `KDE_LONG` in `crates/check-scirs2-stats/src/expected.rs`. `KDE2D` is right at all 13
  points of `gaussian_kde_2d`.
- Off-grid (scratch scans, not committed, rule 6; numpy `default_rng(seed)`): seed 10906, 80 normal samples of 2 to 39 values at 4 places each: none wrong, worst 1.1e-15. Seed 10907, the same moved by 1e4, 1e8 and 1e12: none wrong (SciPy: 182 to 240 of 240 wrong, up to 7e-4). Seed 10908, sizes from 1e-300 to
  1e300: none wrong. Seed 10909, three values repeated: 2 of 12 wrong at 10,000 values (1.5e-13), 11 of 12 at 100,000 (1.4e-12); 100,000 different normal values: 7.7e-15.
- Part 130: the rules of thumb have faults of their own. `silverman_bandwidth` and `scott_bandwidth` give 1 for constant data and infinity or 1 at sizes above about 1e154 or below 1e-162, and `silverman_bandwidth` subtracts two rounded quartiles (up to 1e-2 off at 1e13 times the spread). New dataset `bandwidth_rules`, 21 points: they fail 11, list `BANDWIDTH_RULES`; the formula with numpy's quartiles fails 9.
  Route `_mp_bandwidth_rules` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`.
- Gap-map row `scipy.stats.gaussian_kde`, where the crate is a partial match (one or two dimensions, the bandwidth in place of SciPy's factor).
- Nothing was sent to the crate's authors.
