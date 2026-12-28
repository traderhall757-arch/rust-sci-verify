//! The summaries of a sample and the density estimates of `scirs2_stats_fix` (the fifth patch in
//! `fixes/scirs2-stats/`) on the datasets of scirs2-stats, by group with the bound of its errors.

use harness::{Check, Dataset, FunctionResult, Outcome, Point, workspace_root};
use scirs2_core::ndarray::{Array1, Array2};
use scirs2_stats::KernelType;
use scirs2_stats::error::StatsResult;
use scirs2_stats::kde::Kernel;
use scirs2_stats_fix::kde::{KDE2D, KernelDensityEstimate, scott_bandwidth, silverman_bandwidth};
use scirs2_stats_fix::mixture_models::kde::{KernelDensityEstimator, kernel_density_estimation};
use scirs2_stats_fix::{
    iqr, iqr_simd, kurtosis, normalize_inplace, quantile_simd, quickselect_simd, skew,
};

use crate::verify::{
    as_given, density_1d, density_2d, estimator_1d, estimator_2d, of_sample, places_in_space,
    quartile_method, round_kernels, scalar, standard_scores,
};

/// `iqr` by `f(sample, q)`, which gives a quantile by the point's method.
fn quartile_range_by(p: &Point, f: impl Fn(&mut Array1<f64>, f64) -> StatsResult<f64>) -> Outcome {
    let mut x = Array1::from(p.inputs["x"].clone());
    scalar(f(&mut x, 0.75).and_then(|high| Ok(high - f(&mut x, 0.25)?)))
}

/// The points of `iqr` with the method "lower", whose quartiles are values of the sample.
fn lower_quartiles() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "iqr").expect("points");
    data.points.retain(|p| quartile_method(p) == "lower");
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the {} points with the method lower. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The interquartile range, skewness, kurtosis and standard scores; the tolerance is 1e-13.
pub(crate) fn summaries() -> (f64, Vec<FunctionResult>) {
    let range = |p: &Point| of_sample(p, |x| iqr(x, Some(quartile_method(p))));
    let range_simd = |p: &Point| {
        let mut x = Array1::from(p.inputs["x"].clone());
        scalar(iqr_simd(&mut x.view_mut(), 1.5, quartile_method(p), false))
    };
    let skewness = |p: &Point| of_sample(p, |x| skew(x, true, None));
    let pearson = |p: &Point| of_sample(p, |x| kurtosis(x, false, true, None));
    let results = vec![
        Check {
            function: "scirs2_stats_fix::iqr",
            dataset: "iqr",
            expected: &[],
        }
        .run(range),
        Check {
            function: "scirs2_stats_fix::iqr",
            dataset: "iqr_offset",
            expected: &[],
        }
        .run(range),
        Check {
            function: "scirs2_stats_fix::iqr_simd",
            dataset: "iqr",
            expected: &[],
        }
        .run(range_simd),
        Check {
            function: "scirs2_stats_fix::iqr_simd",
            dataset: "iqr_offset",
            expected: &[],
        }
        .run(range_simd),
        // The two quartiles by themselves; far from 0 their difference has digits of its own to lose.
        Check {
            function: "scirs2_stats_fix::quantile_simd",
            dataset: "iqr",
            expected: &[],
        }
        .run(|p| {
            quartile_range_by(p, |x, q| {
                quantile_simd(&mut x.view_mut(), q, quartile_method(p))
            })
        }),
        Check {
            function: "scirs2_stats_fix::quickselect_simd",
            dataset: "iqr",
            expected: &[],
        }
        .run_on(lower_quartiles(), |p| {
            quartile_range_by(p, |x, q| {
                let x = x.as_slice_mut().expect("one piece");
                let quarters = if q > 0.5 { 3 } else { 1 };
                Ok(quickselect_simd(x, quarters * (x.len() - 1) / 4))
            })
        }),
        Check {
            function: "scirs2_stats_fix::skew",
            dataset: "skew",
            expected: &[],
        }
        .run(skewness),
        Check {
            function: "scirs2_stats_fix::skew",
            dataset: "skew_offset",
            expected: &[],
        }
        .run(skewness),
        Check {
            function: "scirs2_stats_fix::kurtosis",
            dataset: "kurtosis",
            expected: &[],
        }
        .run(pearson),
        Check {
            function: "scirs2_stats_fix::kurtosis",
            dataset: "kurtosis_offset",
            expected: &[],
        }
        .run(pearson),
        Check {
            function: "scirs2_stats_fix::normalize_inplace",
            dataset: "zscore",
            expected: &[],
        }
        .run(|p| standard_scores(p, normalize_inplace)),
        Check {
            function: "scirs2_stats_fix::normalize_inplace",
            dataset: "zscore_offset",
            expected: &[],
        }
        .run(|p| standard_scores(p, normalize_inplace)),
    ];
    (1e-14, results)
}

fn fixed_bandwidth(
    kernel: KernelType,
    data: &Array2<f64>,
    h: f64,
    places: &Array2<f64>,
) -> StatsResult<Array1<f64>> {
    let mut kde = KernelDensityEstimator::new(kernel, h, as_given());
    kde.fit(&data.view())?;
    kde.score_samples(&places.view())
}

fn round(data: &Array2<f64>, h: f64, places: &Array2<f64>) -> StatsResult<Array1<f64>> {
    fixed_bandwidth(KernelType::Gaussian, data, h, places)
}

fn one_call(data: &Array2<f64>, h: f64, places: &Array2<f64>) -> StatsResult<Array1<f64>> {
    let kernel = Some(KernelType::Gaussian);
    kernel_density_estimation(&data.view(), &places.view(), kernel, Some(h))
}

/// The density estimates with a given bandwidth and the rules for it; the tolerance is 1e-13.
pub(crate) fn density_estimates() -> (f64, Vec<FunctionResult>) {
    let batch = |x: &[f64], h: f64, places: &[f64]| {
        KernelDensityEstimate::with_bandwidth(x, h, Kernel::Gaussian).evaluate_batch(places)
    };
    let single = |x: &[f64], h: f64, places: &[f64]| {
        let kde = KernelDensityEstimate::with_bandwidth(x, h, Kernel::Gaussian);
        places.iter().map(|place| kde.evaluate(*place)).collect()
    };
    let rules = |p: &Point, f: fn(&[f64]) -> [f64; 2]| {
        Outcome::Value(f(&p.inputs["x"]).iter().map(|h| vec![*h]).collect())
    };
    let results = vec![
        Check {
            function: "scirs2_stats_fix::kde::KernelDensityEstimate::with_bandwidth",
            dataset: "gaussian_kde",
            expected: &[],
        }
        .run(|p| density_1d(p, batch)),
        Check {
            function: "scirs2_stats_fix::kde::KernelDensityEstimate::evaluate_batch",
            dataset: "gaussian_kde_offset",
            expected: &[],
        }
        .run(|p| density_1d(p, batch)),
        Check {
            function: "scirs2_stats_fix::kde::KernelDensityEstimate::evaluate",
            dataset: "gaussian_kde",
            expected: &[],
        }
        .run(|p| density_1d(p, single)),
        Check {
            function: "scirs2_stats_fix::kde::KDE2D::with_bandwidths",
            dataset: "gaussian_kde_2d",
            expected: &[],
        }
        .run(|p| {
            density_2d(p, |[x, y], [hx, hy]| {
                let kde = KDE2D::with_bandwidths(x, y, hx, hy, Kernel::Gaussian)?;
                Ok(move |a, b| kde.evaluate(a, b))
            })
        }),
        Check {
            function: "scirs2_stats_fix::kde::silverman_bandwidth",
            dataset: "bandwidth_rules",
            expected: &[],
        }
        .run(|p| rules(p, |x| [silverman_bandwidth(x), scott_bandwidth(x)])),
        Check {
            function: "scirs2_stats_fix::kde::scott_bandwidth",
            dataset: "bandwidth_rules",
            expected: &[],
        }
        .run(|p| rules(p, |x| [silverman_bandwidth(x), scott_bandwidth(x)])),
        // Without a bandwidth both take Silverman's rule.
        Check {
            function: "scirs2_stats_fix::kde::KernelDensityEstimate::bandwidth",
            dataset: "bandwidth_rules",
            expected: &[],
        }
        .run(|p| {
            rules(p, |x| {
                let kde = KernelDensityEstimate::new(x, Kernel::Gaussian);
                [kde.bandwidth(), scott_bandwidth(x)]
            })
        }),
        Check {
            function: "scirs2_stats_fix::kde::KernelDensityEstimate::with_weights",
            dataset: "bandwidth_rules",
            expected: &[],
        }
        .run(|p| {
            rules(p, |x| {
                let weights = vec![1.0; x.len()];
                let kde = KernelDensityEstimate::with_weights(x, &weights, Kernel::Gaussian);
                [kde.expect("weights").bandwidth(), scott_bandwidth(x)]
            })
        }),
        Check {
            function: "scirs2_stats_fix::mixture_models::kde::KernelDensityEstimator::fit",
            dataset: "gaussian_kde",
            expected: &[],
        }
        .run(|p| estimator_1d(p, round)),
        Check {
            function: "scirs2_stats_fix::mixture_models::kde::KernelDensityEstimator::fit",
            dataset: "gaussian_kde_offset",
            expected: &[],
        }
        .run(|p| estimator_1d(p, round)),
        Check {
            function: "scirs2_stats_fix::mixture_models::kde::KernelDensityEstimator::score_samples",
            dataset: "gaussian_kde_2d",
            expected: &[],
        }
        .run_on(round_kernels(), |p| estimator_2d(p, round)),
        Check {
            function: "scirs2_stats_fix::mixture_models::kde::KernelDensityEstimator::score_samples",
            dataset: "kernel_density",
            expected: &[],
        }
        .run(|p| places_in_space(p, fixed_bandwidth)),
        Check {
            function: "scirs2_stats_fix::mixture_models::kde::kernel_density_estimation",
            dataset: "gaussian_kde",
            expected: &[],
        }
        .run(|p| estimator_1d(p, one_call)),
        Check {
            function: "scirs2_stats_fix::mixture_models::kde::kernel_density_estimation",
            dataset: "gaussian_kde_offset",
            expected: &[],
        }
        .run(|p| estimator_1d(p, one_call)),
    ];
    (5e-14, results)
}

/// Where the datasets do not go: what is refused, single precision, workers, weights, other kernels, samples without
/// a density, and the bandwidths that the estimators choose.
mod elsewhere {
    #![expect(clippy::float_cmp, reason = "exact results are meant")]

    use super::*;
    use scirs2_core::ndarray::{Axis, array};
    use scirs2_stats as release;
    use scirs2_stats::{BandwidthMethod, KDEConfig};

    #[track_caller]
    fn close(got: f64, want: f64) {
        assert!((got - want).abs() <= 1e-14 * want.abs(), "{got:e} {want:e}");
    }

    fn refusal<T>(r: StatsResult<T>) -> String {
        r.err().expect("an error").to_string()
    }

    /// Reference values: mpmath with 50 digits.
    #[test]
    fn corrected_shapes_and_scores() {
        let x = array![1.0, 2.0, 4.0, 7.0, 11.0];
        close(
            skew(&x.view(), true, None).expect("a value"),
            0.5504818825631803,
        );
        close(
            skew(&x.view(), false, None).expect("a value"),
            0.8206099398622182,
        );
        for (fisher, bias, want) in [
            (false, true, 1.893939393939394),
            (true, true, 1.893939393939394 - 3.0),
            (false, false, 3.0 - 0.42424242424242425),
            (true, false, -0.42424242424242425),
        ] {
            close(
                kurtosis(&x.view(), fisher, bias, None).expect("a value"),
                want,
            );
        }
        let mut z = x.clone();
        normalize_inplace(&mut z.view_mut(), 1).expect("scores");
        close(z[0], -0.9847319278346619);
        close(z[4], 1.4770978917519928);
        let narrow = x.mapv(|v: f64| v as f32);
        let got = skew(&narrow.view(), false, None).expect("a value");
        assert!((got - 0.820_609_9).abs() < 2e-7, "{got}");
        let got = kurtosis(&narrow.view(), true, false, None).expect("a value");
        assert!((got + 0.424_242_4).abs() < 1e-7, "{got}");
        let mut z = narrow.clone();
        normalize_inplace(&mut z.view_mut(), 0).expect("scores");
        assert!((z[0] + 1.100_963_8).abs() < 2e-7);
        assert_eq!(iqr(&narrow.view(), None).expect("a range"), 5.0);
    }

    /// More than 10,000 values are added up in parts: the same within rounding, for every number of workers.
    #[test]
    fn workers_agree() {
        for n in [10_000, 10_001, 20_011] {
            let x = Array1::from_shape_fn(n, |i| ((i * 7919) % 1009) as f64 + 1e9);
            for f in [
                |x: &Array1<f64>, w| skew(&x.view(), true, w),
                |x: &Array1<f64>, w| kurtosis(&x.view(), true, true, w),
            ] {
                let one = f(&x, None).expect("a value");
                for workers in [0, 1, 2, 3, 7] {
                    let got = f(&x, Some(workers)).expect("a value");
                    assert!((got - one).abs() < 1e-15, "{n} {workers}: {got:e} {one:e}");
                }
            }
        }
    }

    #[test]
    fn the_same_samples_are_refused() {
        for n in 0..5 {
            let x = Array1::from_shape_fn(n, |i| (i * i) as f64);
            let (r, f) = (
                release::skew(&x.view(), true, None),
                skew(&x.view(), true, None),
            );
            assert_eq!((r.is_err(), f.is_err()), (n < 3, n < 3));
            if n < 3 {
                assert_eq!(refusal(r), refusal(f));
            }
            let (r, f) = (
                release::kurtosis(&x.view(), true, true, None),
                kurtosis(&x.view(), true, true, None),
            );
            assert_eq!((r.is_err(), f.is_err()), (n < 4, n < 4));
            if n < 4 {
                assert_eq!(refusal(r), refusal(f));
            }
            for ddof in 0..3 {
                let done = normalize_inplace(&mut x.clone().view_mut(), ddof);
                assert_eq!(done.is_ok(), n > ddof && n > 1, "{n} {ddof}");
            }
        }
        let mut none = Array1::<f64>::zeros(0);
        assert_eq!(
            refusal(iqr(&none.view(), None)),
            refusal(release::iqr(&none.view(), None))
        );
        assert_eq!(
            refusal(iqr_simd(&mut none.clone().view_mut(), 1.5, "linear", false)),
            refusal(release::iqr_simd(
                &mut none.clone().view_mut(),
                1.5,
                "linear",
                false
            ))
        );
        for (x, q, method) in [
            (Array1::zeros(0), 0.5, "linear"),
            (Array1::zeros(4), -0.1, "linear"),
            (Array1::zeros(4), 1.1, "linear"),
            (Array1::zeros(4), 0.5, "cubic"),
        ] {
            none = x;
            assert_eq!(
                refusal(quantile_simd(&mut none.view_mut(), q, method)),
                refusal(release::quantile_simd(&mut none.view_mut(), q, method))
            );
        }
        let mut x = array![1.0, 2.0, 4.0, 8.0, 16.0];
        assert!(iqr_simd(&mut x.view_mut(), 1.5, "cubic", false).is_err());
        // As before, `iqr` takes an unknown method for the default.
        assert_eq!(iqr(&x.view(), Some("cubic")).expect("a range"), 6.0);
        assert_eq!(iqr(&x.view(), None).expect("a range"), 6.0);
    }

    /// Constant samples have no shape, whatever their mean rounds to.
    #[test]
    fn constant_samples() {
        for v in [0.0, 0.1, 1e300, 1e-300] {
            let mut x = Array1::<f64>::from_elem(10, v);
            assert!(skew(&x.view(), true, None).expect("NaN").is_nan());
            assert!(refusal(kurtosis(&x.view(), true, true, None)).contains("zero"));
            assert!(refusal(normalize_inplace(&mut x.view_mut(), 0)).contains("zero variance"));
            assert_eq!(x, Array1::from_elem(10, v));
            assert_eq!(iqr(&x.view(), None).expect("a range"), 0.0);
        }
    }

    /// Selection in samples of every short length, with and without equal values, against a sort.
    #[test]
    fn selection_agrees_with_a_sort() {
        for n in 1..=70_usize {
            for modulus in [2, 5, 1009] {
                let x: Vec<f64> = (0..n).map(|i| (i * i * 7919 % modulus) as f64).collect();
                let mut sorted = x.clone();
                sorted.sort_by(f64::total_cmp);
                for (k, want) in sorted.iter().enumerate() {
                    let mut y = x.clone();
                    assert_eq!(quickselect_simd(&mut y, k), *want, "{n} {k} {x:?}");
                    y.sort_by(f64::total_cmp);
                    assert_eq!(y, sorted, "values were lost");
                }
                let mut y = Array1::from(x);
                for (q, want) in [(0.0, sorted[0]), (1.0, sorted[n - 1])] {
                    let got = quantile_simd(&mut y.view_mut(), q, "linear");
                    assert_eq!(got.expect("a quantile"), want);
                }
            }
        }
    }

    #[test]
    fn quantiles_between_two_values() {
        // At 7 / 4 between 2 and 4, and at 7 / 2 between 8 and 16.
        let x = [64.0, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 128.0];
        for (method, quarter, half) in [
            ("linear", 3.5, 12.0),
            ("lower", 2.0, 8.0),
            ("higher", 4.0, 16.0),
            ("midpoint", 3.0, 12.0),
            ("nearest", 4.0, 16.0),
        ] {
            let mut y = Array1::from(x.to_vec());
            for (q, want) in [(0.25, quarter), (0.5, half)] {
                let got = quantile_simd(&mut y.view_mut(), q, method);
                assert_eq!(got.expect("a quantile"), want, "{method} {q}");
            }
        }
        // Halfway behind an even index the lower value is the nearest one.
        let mut y = array![1.0, 2.0];
        let got = quantile_simd(&mut y.view_mut(), 0.5, "nearest");
        assert_eq!(got.expect("a quantile"), 1.0);
        // The distance between two quartiles' neighbours overflows here, the range does not.
        let wide = array![-1.7e308, 1.6e308, 1.7e308, 1.7e308];
        close(iqr(&wide.view(), None).expect("a range"), 9.25e307);
    }

    /// Reference values: mpmath with 50 digits.
    #[test]
    fn weights_and_kernels_with_an_edge() {
        let weighted = |x: &[f64], w: &[f64], kernel| {
            KernelDensityEstimate::with_weights(x, w, kernel).expect("weights")
        };
        let kde = |x, y| {
            KDE2D::with_bandwidths(&[x], &[y], 2.0, 4.0, Kernel::Epanechnikov).expect("bandwidths")
        };
        // u = 3 / 4 in both directions, far from 0.
        close(
            kde(30.0, -50.0).evaluate(31.5, -47.0),
            0.1640625 * 0.08203125,
        );
        // Whole weights count the values.
        let (x, w) = ([0.0, 1.0, 2.0, 3.0, 100.0], [1.0, 3.0, 0.0, 2.0, 1.0]);
        for kernel in [Kernel::Gaussian, Kernel::Epanechnikov] {
            let kde = weighted(&x, &w, kernel);
            let h = kde.bandwidth();
            close(h, 0.9735846228506357);
            let counted = [0.0, 1.0, 1.0, 1.0, 3.0, 3.0, 100.0];
            let counted = KernelDensityEstimate::with_bandwidth(&counted, h, kernel);
            for place in [0.0, 0.7, 1.0, 2.5, 50.0, 100.5] {
                close(kde.evaluate(place), counted.evaluate(place));
            }
            assert_eq!(weighted(&x, &[0.0; 5], kernel).evaluate(1.0), 0.0);
            // The same in another unit.
            let kde_32 = weighted(&x.map(|v| 32.0 * v), &w, kernel);
            close(32.0 * kde_32.evaluate(22.5), kde.evaluate(0.703125));
        }
        assert!(KernelDensityEstimate::with_weights(&x, &w[1..], Kernel::Gaussian).is_err());
        let negative = [1.0, -1.0, 1.0, 1.0, 1.0];
        assert!(KernelDensityEstimate::with_weights(&x, &negative, Kernel::Gaussian).is_err());
        // 3 / 4 (1 - u^2) / h at u = 1 / 4, and nothing beyond the edge.
        let kde = KernelDensityEstimate::with_bandwidth(&[0.0], 2.0, Kernel::Epanechnikov);
        close(kde.evaluate(0.5), 0.3515625);
        assert_eq!([kde.evaluate(2.0), kde.evaluate(-2.5)], [0.0, 0.0]);
        let kde = KDE2D::with_bandwidths(&[0.0], &[0.0], 2.0, 4.0, Kernel::Epanechnikov);
        let kde = kde.expect("bandwidths");
        close(kde.evaluate(0.5, 1.0), 0.3515625 * 0.17578125);
        assert_eq!([kde.evaluate(0.5, 5.0), kde.evaluate(3.0, 1.0)], [0.0, 0.0]);
        // A kernel that does not vanish at its edge counts a value there.
        let kde = KernelDensityEstimate::with_bandwidth(&[0.0, 9.0], 2.0, Kernel::Uniform);
        assert_eq!([kde.evaluate(2.0), kde.evaluate(2.5)], [0.125, 0.0]);
        let kde = KDE2D::with_bandwidths(&[0.0], &[0.0], 2.0, 2.0, Kernel::Uniform);
        assert_eq!(kde.expect("bandwidths").evaluate(2.0, -2.0), 0.0625);
    }

    #[test]
    fn samples_without_a_density() {
        for h in [0.0, -1.0, f64::NAN] {
            let kde = KernelDensityEstimate::with_bandwidth(&[0.0, 1.0], h, Kernel::Gaussian);
            assert!(kde.evaluate(0.0).is_nan() && kde.evaluate(0.5).is_nan());
            assert_eq!(kde.bandwidth() == 0.0, h == 0.0);
        }
        let empty = KernelDensityEstimate::new(&[], Kernel::Gaussian);
        assert_eq!((empty.bandwidth(), empty.evaluate(0.0)), (1.0, 0.0));
        assert_eq!(scott_bandwidth(&[]), 1.0);
        for x in [&[5.0][..], &[0.1; 10]] {
            assert_eq!([silverman_bandwidth(x), scott_bandwidth(x)], [0.0, 0.0]);
            let y: Vec<f64> = (0..x.len()).map(|i| i as f64).collect();
            assert!(KDE2D::new(x, &y, Kernel::Gaussian).is_err());
            assert!(KDE2D::new(&y, x, Kernel::Gaussian).is_err());
        }
        // Two values have a standard deviation, 2^(1/2); without a range between the quartiles it stands alone.
        close(scott_bandwidth(&[1.0, 3.0]), 1.3037819337322663);
        let mut single = [1.0; 32];
        single[7] = 9.0;
        close(silverman_bandwidth(&single), 0.6363961030678927);
        let two = |x: &[f64], y: &[f64], hx, hy| {
            KDE2D::with_bandwidths(x, y, hx, hy, Kernel::Gaussian).is_ok()
        };
        assert!(two(&[0.0], &[1.0], 1.0, 1.0) && !two(&[], &[], 1.0, 1.0));
        assert!(!two(&[0.0], &[1.0, 2.0], 1.0, 1.0));
        assert!(!two(&[0.0], &[1.0], 0.0, 1.0) && !two(&[0.0], &[1.0], 1.0, 0.0));
        // Each direction has its own rule.
        let (x, y) = ([0.0, 1.0, 2.0, 3.0, 100.0], [3.0, 1.0, 2.0, 5.0, 4.0]);
        let kde = KDE2D::new(&x, &y, Kernel::Gaussian).expect("bandwidths");
        let (hx, hy) = (silverman_bandwidth(&x), silverman_bandwidth(&y));
        let same = KDE2D::with_bandwidths(&x, &y, hx, hy, Kernel::Gaussian).expect("bandwidths");
        assert_eq!(kde.evaluate(1.0, 2.5), same.evaluate(1.0, 2.5));
    }

    fn estimator(
        method: BandwidthMethod,
        h: f64,
        x: &Array2<f64>,
        at: &Array2<f64>,
    ) -> StatsResult<Array1<f64>> {
        let config = KDEConfig {
            bandwidth_method: method,
            ..KDEConfig::default()
        };
        let mut kde = KernelDensityEstimator::new(KernelType::Gaussian, h, config);
        kde.fit(&x.view())?;
        kde.score_samples(&at.view())
    }

    /// The factors by Scott, n^(-1 / (d + 4)), and Silverman, (4 / (d + 2))^(1 / (d + 4)) times that. The
    /// method for cross-validation takes Scott's, as in the release.
    #[test]
    fn the_estimator_chooses_a_bandwidth() {
        for d in [1, 2, 3] {
            let x = Array2::from_shape_fn((7, d), |(i, j)| ((i * i + 3 * j * i) % 11) as f64 / 4.0);
            let at = Array2::from_elem((1, d), 0.75);
            let dimensions = d as f64;
            let scott = 7f64.powf(-1.0 / (dimensions + 4.0));
            let silverman = (4.0 / (dimensions + 2.0)).powf(1.0 / (dimensions + 4.0)) * scott;
            for (method, h) in [
                (BandwidthMethod::Scott, scott),
                (BandwidthMethod::CrossValidation, scott),
                (BandwidthMethod::Silverman, silverman),
            ] {
                let got = estimator(method, 9.0, &x, &at).expect("a density")[0];
                let want = estimator(BandwidthMethod::Fixed, h, &x, &at).expect("a density")[0];
                assert_eq!(got, want);
            }
            let got = kernel_density_estimation(&x.view(), &at.view(), None, None);
            let want = estimator(BandwidthMethod::Fixed, scott, &x, &at).expect("a density");
            assert_eq!(got.expect("a density"), want);
        }
    }

    #[test]
    fn the_estimator_refuses() {
        let (x, at) = (array![[0.0, 0.0], [1.0, 0.0]], array![[0.5, 0.25]]);
        for h in [0.0, -1.0, f64::NAN] {
            assert!(estimator(BandwidthMethod::Fixed, h, &x, &at).is_err());
        }
        let fixed = |x: &Array2<f64>, at: &Array2<f64>| {
            estimator(BandwidthMethod::Fixed, 1.0, x, at).is_ok()
        };
        assert!(fixed(&x, &at));
        assert!(!fixed(&Array2::zeros((0, 2)), &at));
        assert!(!fixed(&x, &array![[0.5]]));
        assert!(!fixed(&array![[f64::NAN, 0.0]], &at));
        assert!(!fixed(&x, &array![[f64::NAN, 0.0]]));
        let kde = KernelDensityEstimator::new(KernelType::Gaussian, 1.0, as_given());
        assert!(kde.score_samples(&at.view()).is_err());
        // The edge of a kernel belongs to it.
        let at = array![[2.0], [2.5]];
        let edge = kernel_density_estimation(
            &array![[0.0]].view(),
            &at.view(),
            Some(KernelType::Uniform),
            Some(2.0),
        );
        assert_eq!(edge.expect("densities"), array![0.25, 0.0]);
        let narrow = x.mapv(|v| v as f32);
        let at = array![[0.5_f32, 0.25]];
        let got = kernel_density_estimation(
            &narrow.view(),
            &at.view(),
            Some(KernelType::Cosine),
            Some(2.0),
        );
        assert!((got.expect("a density")[0] - 0.155_683_26).abs() < 2e-8);
    }

    /// Far out the exponential underflows where the density of a narrow kernel in many dimensions does not:
    /// 40 dimensions, h = 1e-9, one value at a distance of 38.7 h. Reference values: mpmath with 50 digits.
    #[test]
    fn narrow_kernels_in_many_dimensions() {
        let x = Array2::zeros((1, 40));
        let mut at = Array2::zeros((2, 40));
        at[[0, 0]] = 38.7e-9;
        at[[1, 0]] = 1.0;
        let got = estimator(BandwidthMethod::Fixed, 1e-9, &x, &at).expect("densities");
        let want = 6.563739431102755e+18;
        assert!((got[0] / want - 1.0).abs() < 1e-12, "{:e}", got[0]);
        assert_eq!(got[1], 0.0);
        // The mean over the points, not the sum.
        let twice = Array2::zeros((2, 40));
        let got = estimator(BandwidthMethod::Fixed, 1e-9, &twice, &at).expect("densities");
        assert!((got[0] / want - 1.0).abs() < 1e-12, "{:e}", got[0]);
        let far = Array2::from_elem((1, 40), 1e200);
        let got = estimator(BandwidthMethod::Fixed, 1.0, &x, &far).expect("densities");
        assert_eq!(got.sum_axis(Axis(0))[()], 0.0);
        // The exponential is an ordinary number here, the height of the kernel is none.
        let at = at.mapv(|v| if v == 38.7e-9 { 16.6e-9 } else { v });
        let got = estimator(BandwidthMethod::Fixed, 1e-9, &x, &at).expect("densities");
        assert!(
            (got[0] / 1.5823731903743975e+284 - 1.0).abs() < 1e-12,
            "{:e}",
            got[0]
        );
    }
}
