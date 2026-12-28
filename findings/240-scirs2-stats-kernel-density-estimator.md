# 240: scirs2-stats KernelDensityEstimator has the wrong constant from two dimensions on, and kernel_density_estimation ignores the bandwidth it is given

- **Crate / version:** scirs2-stats 0.6.6 (`KernelDensityEstimator`, `kernel_density_estimation`; without default features)
- **Severity:** high (silently wrong for every input of the kind named)
- **Status:** approved (Claude, checklist complete, 2026-12-24)
- **Affected inputs:** (1) `kernel_density_estimation(data, points, kernel, Some(h))`: every h. The result is that for Scott's factor n^(-1 / (d + 4)). (2) `KernelDensityEstimator` with the Gaussian kernel in two or more dimensions: every density is
  too large by (2 pi)^((d - 1) / 2), 2.5 times in two dimensions, 6.3 times in three. (3) Distances below about 1e-153 or above 1e154: 0, or a kernel at its peak. In one dimension, with `BandwidthMethod::Fixed` and ordinary sizes, the estimator is right.

## Reproduction

```rust
// cargo new repro && cd repro && cargo add scirs2-stats@=0.6.6 --no-default-features
// cargo add scirs2-core@=0.6.6 --no-default-features
use scirs2_core::ndarray::{Array2, array};
use scirs2_stats::{BandwidthMethod, KDEConfig, KernelDensityEstimator, KernelType, kernel_density_estimation};
fn fixed(x: &Array2<f64>, h: f64, at: &Array2<f64>) -> f64 {
    let config = KDEConfig { bandwidth_method: BandwidthMethod::Fixed, ..KDEConfig::default() };
    let mut kde = KernelDensityEstimator::new(KernelType::Gaussian, h, config);
    kde.fit(&x.view()).unwrap();
    kde.score_samples(&at.view()).unwrap()[0]
}
fn main() {
    // One value at 0, bandwidth 1: at 0 the density is (2 pi)^(-d/2) in d dimensions.
    println!("1-D: {:?}", fixed(&array![[0.0]], 1.0, &array![[0.0]]));
    println!("2-D: {:?}", fixed(&array![[0.0, 0.0]], 1.0, &array![[0.0, 0.0]]));
    println!("3-D: {:?}", fixed(&array![[0.0, 0.0, 0.0]], 1.0, &array![[0.0, 0.0, 0.0]]));
    // Four values; whatever bandwidth is given, the answer is the one for 4^(-1/5) = 0.758.
    let (x, at) = (array![[0.0], [1.0], [2.0], [3.0]], array![[1.5]]);
    for h in [0.1, 1.0, 10.0] {
        let d = kernel_density_estimation(&x.view(), &at.view(), Some(KernelType::Gaussian), Some(h));
        println!("h {h}: {:?}, with the bandwidth fixed {:?}", d.unwrap()[0], fixed(&x, h, &at));
    }
    // 0 and s with bandwidth s, at s / 2: the density times s is 0.35206532676429947.
    for s in [1.0, 1e-160, 1e-170, 1e160] {
        println!("s {s:e}: {:?}", fixed(&array![[0.0], [s]], s, &array![[s / 2.0]]) * s);
    }
}
```

Output:

```text
1-D: 0.3989422804014327
2-D: 0.3989422804014327
3-D: 0.3989422804014327
h 0.1: 0.2488467897421366, with the bandwidth fixed 7.433597573671488e-6
h 1: 0.2488467897421366, with the bandwidth fixed 0.24079146121509562
h 10: 0.2488467897421366, with the bandwidth fixed 0.03964616225013265
s 1e0: 0.3520653267642995
s 1e-160: 0.35206581669951115
s 1e-170: 0.3989422804014327
s 1e160: 0.0
```

## Expected

| Input | Crate | mpmath (true value) | SciPy `gaussian_kde` |
|---|---|---|---|
| one value at 0, h = 1, density at 0, 2-D | 0.3989422804014327 | 0.15915494309189534 | needs more values |
| the same, 3-D | 0.3989422804014327 | 0.06349363593424097 | needs more values |
| [0, 1, 2, 3] at 1.5, h = 0.1 (one call) | 0.2488467897421366 | 7.4335975736714984e-6 | 7.433597573671489e-6 |
| h = 1 | 0.2488467897421366 | 0.2407914612150956 | 0.24079146121509562 |
| h = 10 | 0.2488467897421366 | 0.039646162250132645 | 0.03964616225013265 |
| 0 and s at s / 2, h = s = 1e160, times s | 0 | 0.35206532676429948 | ValueError |

The first two rows are (2 pi)^(-d / 2), the height of the normal density in d dimensions. On `gaussian_kde_2d` SciPy agrees with mpmath at all 13 points, within 1.7e-15.

## Fix

Milestone 14, part 130 (2026-12-27): [the fifth scirs2-stats patch](../fixes/scirs2-stats/0005-Fix-the-skewness-kurtosis-quartiles-standard-scores-.patch), held, not submitted (rule 8). `kernel_density_estimation` uses the bandwidth it is given. The estimator divides by
the integral of the kernel over the space of the data (DLMF 5.19.4 for the ball; by parts for the cosine), works with the logarithm of that constant, and measures distances in bandwidths. A bandwidth that is not positive is an error. Fixed in full: checked as `scirs2_stats_fix::mixture_models::kde` ([reports/scirs2-stats-fix-0.1.0.md](../reports/scirs2-stats-fix-0.1.0.md)), all 30 points of `gaussian_kde` (6 failed, and 30 for the one call), all 18
of `gaussian_kde_offset` (18 for the one call), the 11 of `gaussian_kde_2d` (11 failed) and all 155 of `kernel_density` (78 failed) pass, worst 8.9e-15 (tolerance 1e-13).

Off-grid (scratch scan, seed 13041): 478 densities in two to five dimensions with all five kernels: the release is wrong at 322, the fix at none.

Left as it is: Scott's and Silverman's factors are not multiplied by the spread of the data, and `KernelDensityEstimator::new(kernel, h, KDEConfig::default())` replaces h by Scott's factor, because the default configuration asks for that rule.

## Notes

- Root causes: (1) `src/mixture_models/kde.rs:240` builds the estimator with `KDEConfig::default()`, whose method is Scott's rule, and `fit` (line 94) then overwrites the bandwidth given. `KernelDensityEstimator::new(kernel, h, KDEConfig::default())` does the same. (2) The Gaussian kernel (line 181) has the factor (2 pi)^(-1/2) for
  one dimension, whatever the data's. (3) `compute_distance` (line 168) squares the differences before it divides by the bandwidth.
- Scott's factor is also taken as the bandwidth itself, not times the data's standard deviation as in SciPy, so the default suits only data with a spread of about 1. Not judged here: the datasets give the bandwidth.
- Checklist step 2 (part 109): `_mp_gaussian_kde` (finding 239) and `_mp_gaussian_kde_2d` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py` against sums of products of normal densities. The crate's estimator fails 6 of 30 points of
  `gaussian_kde` (4 extreme sizes, 2 long samples as in finding 239), none of `gaussian_kde_offset` and all 11 of `gaussian_kde_2d` that have one bandwidth for both directions; `kernel_density_estimation` fails all 30 and all 18. Lists `KDE_ANY_*` and `KDE_CALL*` in `crates/check-scirs2-stats/src/expected.rs`.
- Off-grid (scratch scans, not committed, rule 6; numpy `default_rng(10906)`, 80 normal samples of 2 to 39 values at 4 places in each number of dimensions): the estimator is right at all 320 places in 1-D; in 2-D and 3-D wrong at all, the ratio 2.50663 and 6.28319 every time; `kernel_density_estimation`
  wrong at all 960. Seed 10908: with values of about 1e-156 69 of 80 wrong, from 1e-160 down and 1e155 up all; none from 1e-153 to 1e153.
- Part 130: the other four kernels (Epanechnikov, uniform, triangular, cosine) have the constant of one dimension too. New dataset `kernel_density`, 155 points in 1, 2, 3 and 5 dimensions with all five kernels: the estimator is right at all in one dimension and wrong at all 78 with a density above 0 in more; list `KERNEL_DENSITY`. The route is `_mp_kernel_density` in `reference/rsv_reference/functions.py`, tested in `reference/tests/test_functions.py`.
- **Use instead:** `kde::KernelDensityEstimate` in one dimension and `kde::KDE2D` in two, in the same crate (finding 239 for what to watch).
- Gap-map row `scipy.stats.gaussian_kde`, where the crate is a partial match.
- Nothing was sent to the crate's authors.
