# 223: scirs2-stats normalize_inplace refuses data with a small spread, returns 0 for large data, and loses digits far from 0

- **Crate / version:** scirs2-stats 0.6.6 (`normalize_inplace(data, ddof)`; with ddof 0 SciPy's `zscore`; without default features)
- **Severity:** high (silently wrong: every score 0 for data above about 1e154, digits lost far from 0); medium for the refusal of small data
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) Data with a standard deviation of 1.49e-8 or less (a variance up to 2.2e-16), for example lengths in metres that differ by nanometres: an error that calls them
  constant. (2) Data with a spread above about 1e154: every score is 0. (3) Data far from 0 compared with their spread: about 3e-13 off at 1e3 times,
  3e-9 at 1e7 times, 3e-7 at 1e9 times. (4) A few samples of about 1e6 values, by up to 1.5e-13. Other data near 0 are right (worst error 1e-15 up to 1,000 values), and constant data give an error, as they should.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::Array1;
use scirs2_stats::normalize_inplace;

fn z(name: &str, x: &[f64]) {
    let mut a = Array1::from(x.to_vec());
    match normalize_inplace(&mut a.view_mut(), 0) {
        Ok(()) => println!("{name}: {:?}", &a.to_vec()[..3.min(x.len())]),
        Err(e) => println!("{name}: error: {e}"),
    }
}

fn main() {
    // true z of [0, 1, 10] at any scale and offset: [-0.8153742483272113, -0.5929994533288809, 1.4083737016560922]
    for s in [1.0, 1e-8, 1e-9, 1e-200, 1e160] {
        z(&format!("scale {s:e}"), &[0.0, s, 10.0 * s]);
    }
    z("offset 1e8", &[1e8, 1e8 + 1.0, 1e8 + 10.0]);
    z("offset 1e12", &[1e12, 1e12 + 1.0, 1e12 + 10.0]);
    z("constant 0.1 x10", &[0.1; 10]);
}
```

Output:

```text
scale 1e0: [-0.8153742483272112, -0.5929994533288808, 1.4083737016560922]
scale 1e-8: [-0.8153742483272113, -0.5929994533288809, 1.4083737016560922]
scale 1e-9: error: Invalid argument: Cannot normalize data with zero variance
scale 1e-200: error: Invalid argument: Cannot normalize data with zero variance
scale 1e160: [-0.0, -0.0, 0.0]
offset 1e8: [-0.8153742497488612, -0.5929994546640484, 1.408373701099267]
offset 1e12: [-0.8153626022132364, -0.5929885156756051, 1.408378263163077]
constant 0.1 x10: error: Invalid argument: Cannot normalize data with zero variance
```

## Expected

| Input | Crate, first value | mpmath (true value) | SciPy `zscore` |
|---|---|---|---|
| [0, 1, 10] x 1e-9 | error | -0.8153742483272113 | -0.8153742483272113 |
| [0, 1, 10] x 1e160 | -0.0 | -0.8153742483272113 | -0.0 (also wrong) |
| [0, 1, 10] + 1e8 | -0.8153742497488612 | -0.8153742483272113 | -0.8153742494317587 (also wrong) |
| [0, 1, 10] + 1e12 | -0.8153626022132364 | -0.8153742483272113 | -0.8153651998402599 (also wrong) |

z does not depend on scale or offset: the scores are (3 v - 11) / sqrt(182), the second route where SciPy is wrong too.

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). `normalize_inplace` takes its mean and its sum of squares from the
private module `centered`, with full precision for long samples too, and refuses only data without any spread. Fixed in full: checked as `scirs2_stats_fix::normalize_inplace` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 65 points of `zscore` (23 failed) and all 69 of `zscore_offset` (42 failed) pass, worst 2.6e-16 (tolerance 1e-13).

Off-grid (scratch scan, seed 13041): 545 samples: the release is wrong at 168, the fix at none. It takes 2 to 3 times as long, 2.4 microseconds for 100 values. `welford_variance` itself is unchanged.

## Notes

- Root causes in `src/memory_efficient.rs`: `normalize_inplace` returns the error when `variance <= F::epsilon()`, a fixed limit that takes no account of the size of the data (1);
  `welford_variance` adds products of deviations, which overflow above about 1e154 (2), and its running mean is rounded at every step and not corrected (3, 4).
- Checklist step 2 (part 103): `_mp_zscore`, tested as in [finding 106](106-sci-rs-zscore.md).
- On `zscore` 23 of 65 points fail (15 small samples with an error, 7 large ones, 1 long one) and on `zscore_offset` 42 of 69; lists `ZSCORE_SMALL`, `ZSCORE_LARGE`, `ZSCORE_LONG` and `ZSCORE_OFFSET` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; seeds and method as in finding 106): seed 10302, 2,060 samples N(0, 1) of 2 to 20,000 values: none fails, worst 4.1e-15. Seed 10303, N(0, 1) + 10^U(a, a + 2): 4, 214, 298, 300 and 300 of 300 fail for a = 0, 2, 4, 6, 8, with
  median errors 2.3e-15, 3.1e-13, 3.2e-11, 3.4e-9 and 2.8e-7. Seed 10304, sizes 10^U(-300, 300): an error for all 900 below 10^-8.2 and for 123 of 300 between 10^-8.2 and 10^-7.2, none wrong from there to 1e150, 0 for
  all 300 above 1e155. Seed 10305, 5,000 constant samples: an error for each. Seed 10306, seven random values repeated 1e5 times: 8 of 40 fail, by up to 1.5e-13.
- `batch_normalize_simd` of the same crate and `standardize_simd` of scirs2-core compute scores too, but always with the sample standard deviation (ddof 1); they are not checked.
- Gap-map row `scipy.stats.zscore`, where sci-rs is the match (finding 106). Nothing was sent to the crate's authors.
