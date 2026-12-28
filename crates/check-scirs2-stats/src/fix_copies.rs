//! The other names of the correlations of `scirs2_stats_fix`, and its rank tests beside a value that is not a number (the
//! seventh patch in `fixes/scirs2-stats/`), on the datasets of scirs2-stats.

use harness::{Check, FunctionResult};
use scirs2_core::ndarray::Axis;
use scirs2_stats_fix::correlation::{kendalltau, spearmanr};
use scirs2_stats_fix::nonparametric::{
    self, kruskal_wallis_h, mann_whitney_u, wilcoxon_signed_rank,
};
use scirs2_stats_fix::simd_enhanced_core::{correlation_simd_enhanced, correlation_ultra_simd};
use scirs2_stats_fix::tests::nonparametric::{kruskal_wallis, mann_whitney, wilcoxon};
use scirs2_stats_fix::tests::normality::ks_2samp;
use scirs2_stats_fix::{
    corrcoef_matrix_simd, corrcoef_parallel_enhanced, corrcoef_parallel_simd,
    partial_correlation_simd, pearson_r_simd, pearson_r_simd_enhanced,
    simd_pearson_correlation_matrix, simd_spearman_correlation_batch, spearman_r_simd,
};

use crate::correlation_copies::{
    coefficients, given_control, in_parts, of_columns, of_two, test_of_two,
};
use crate::more_tests::named;

/// The tolerances are those of `pearson_r`, `spearman_r` and `partial_corr`.
pub(crate) fn correlations() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::pearson_r_simd",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| of_two(p, pearson_r_simd)),
        Check {
            function: "scirs2_stats_fix::pearson_r_simd",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, pearson_r_simd)
        }),
        Check {
            function: "scirs2_stats_fix::pearson_r_simd_enhanced",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_two(p, pearson_r_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats_fix::pearson_r_simd_enhanced",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, pearson_r_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats_fix::simd_enhanced_core::correlation_simd_enhanced",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_two(p, correlation_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats_fix::simd_enhanced_core::correlation_simd_enhanced",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, correlation_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats_fix::simd_enhanced_core::correlation_ultra_simd",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_two(p, correlation_ultra_simd)
        }),
        Check {
            function: "scirs2_stats_fix::simd_enhanced_core::correlation_ultra_simd",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, correlation_ultra_simd)
        }),
        Check {
            function: "scirs2_stats_fix::simd_pearson_correlation_matrix",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| simd_pearson_correlation_matrix(&m))
        }),
        Check {
            function: "scirs2_stats_fix::simd_pearson_correlation_matrix",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| simd_pearson_correlation_matrix(&m))
        }),
        Check {
            function: "scirs2_stats_fix::corrcoef_matrix_simd",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| corrcoef_matrix_simd(&m))
        }),
        Check {
            function: "scirs2_stats_fix::corrcoef_matrix_simd",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| corrcoef_matrix_simd(&m))
        }),
        Check {
            function: "scirs2_stats_fix::corrcoef_parallel_simd",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| corrcoef_parallel_simd(&m, "pearson"))
        }),
        Check {
            function: "scirs2_stats_fix::corrcoef_parallel_simd",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| corrcoef_parallel_simd(&m, "pearson"))
        }),
        Check {
            function: "scirs2_stats_fix::corrcoef_parallel_enhanced",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| {
                corrcoef_parallel_enhanced(&m, "pearson", &in_parts())
            })
        }),
        Check {
            function: "scirs2_stats_fix::corrcoef_parallel_enhanced",
            dataset: "pearsonr_offset",
            expected: &[],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| {
                corrcoef_parallel_enhanced(&m, "pearson", &in_parts())
            })
        }),
        Check {
            function: "scirs2_stats_fix::spearman_r_simd",
            dataset: "spearmanr",
            expected: &[],
        }
        .run_on(coefficients("spearmanr"), |p| of_two(p, spearman_r_simd)),
        Check {
            function: "scirs2_stats_fix::simd_spearman_correlation_batch",
            dataset: "spearmanr",
            expected: &[],
        }
        .run_on(coefficients("spearmanr"), |p| {
            of_two(p, |x, y| {
                let y = y.insert_axis(Axis(1));
                simd_spearman_correlation_batch(x, &y).map(|r| r[0])
            })
        }),
        Check {
            function: "scirs2_stats_fix::partial_correlation_simd",
            dataset: "partial_corr",
            expected: &[],
        }
        .run_on(coefficients("partial_corr"), |p| {
            given_control(p, partial_correlation_simd)
        }),
    ];
    (1.0, results)
}

/// Nothing but NaN is right, so there is no error to bound.
pub(crate) fn undefined_tests() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::correlation::spearmanr",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| spearmanr(x, y, "two-sided"))),
        Check {
            function: "scirs2_stats_fix::correlation::kendalltau",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| kendalltau(x, y, "b", "two-sided"))),
        Check {
            function: "scirs2_stats_fix::tests::nonparametric::wilcoxon",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| wilcoxon(x, y, "wilcox", true))),
        Check {
            function: "scirs2_stats_fix::nonparametric::wilcoxon_signed_rank",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| {
            test_of_two(p, |x, y| {
                named(wilcoxon_signed_rank(x, y, "two-sided", true))
            })
        }),
        Check {
            function: "scirs2_stats_fix::tests::nonparametric::mann_whitney",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| mann_whitney(x, y, "two-sided", true))),
        Check {
            function: "scirs2_stats_fix::nonparametric::mann_whitney_u",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| named(mann_whitney_u(x, y, "two-sided", true)))),
        Check {
            function: "scirs2_stats_fix::tests::normality::ks_2samp",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| ks_2samp(x, y, "two-sided"))),
        Check {
            function: "scirs2_stats_fix::nonparametric::ks_2samp",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| named(nonparametric::ks_2samp(x, y, "two-sided")))),
        Check {
            function: "scirs2_stats_fix::tests::nonparametric::kruskal_wallis",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| kruskal_wallis(&[*x, *y]))),
        Check {
            function: "scirs2_stats_fix::nonparametric::kruskal_wallis_h",
            dataset: "rank_tests_nan",
            expected: &[],
        }
        .run(|p| test_of_two(p, |x, y| named(kruskal_wallis_h(&[*x, *y])))),
    ];
    (0.0, results)
}

/// What the datasets do not hold: matrices of more columns, constant columns, the refusals and the summaries.
mod elsewhere {
    use scirs2_core::ndarray::{Array1, Array2, ArrayView1, ArrayView2, array};
    use scirs2_stats::ParallelCorrelationConfig;
    use scirs2_stats::error::StatsResult;
    use scirs2_stats_fix::correlation::{kendall_tau, pearson_r, spearman_r};
    use scirs2_stats_fix::kde::silverman_bandwidth;
    use scirs2_stats_fix::{iqr, iqr_simd, quantile_simd};

    use super::*;

    fn refusal<T>(r: StatsResult<T>) -> String {
        r.err().expect("an error").to_string()
    }

    /// Six columns of seven values, with ties, none of them constant.
    fn columns() -> Array2<f64> {
        Array2::from_shape_fn((7, 6), |(i, j)| ((i * (j + 2) * 7 + j * i * i) % 11) as f64)
    }

    type Pair = for<'a> fn(&ArrayView1<'a, f64>, &ArrayView1<'a, f64>) -> StatsResult<f64>;

    fn pearson<'a>(x: &ArrayView1<'a, f64>, y: &ArrayView1<'a, f64>) -> StatsResult<f64> {
        pearson_r(x, y)
    }

    fn same_as(matrix: &Array2<f64>, pair: Pair) {
        let data = columns();
        assert_eq!(matrix.dim(), (6, 6));
        for ((i, j), &r) in matrix.indexed_iter() {
            let want = if i == j {
                1.0
            } else {
                pair(&data.column(i.min(j)), &data.column(i.max(j))).expect("a correlation")
            };
            assert!((r - want).abs() < 1e-15, "{i} {j}: {r} {want}");
        }
    }

    #[test]
    fn every_pair_of_columns() {
        let data = columns();
        let data = data.view();
        same_as(
            &simd_pearson_correlation_matrix(&data).expect("a matrix"),
            pearson,
        );
        same_as(&corrcoef_matrix_simd(&data).expect("a matrix"), |x, y| {
            pearson_r(x, y)
        });
        for (method, pair) in [
            ("pearson", pearson as Pair),
            ("spearman", |x, y| spearman_r(x, y)),
            ("kendall", |x, y| kendall_tau(x, y, "b")),
        ] {
            for (min_parallelsize, chunksize, use_simd) in [
                (6, None, true),
                (2, Some(4), false),
                (7, None, false),
                (7, None, true),
            ] {
                let config = ParallelCorrelationConfig {
                    min_parallelsize,
                    chunksize,
                    use_simd,
                    ..Default::default()
                };
                let matrix = corrcoef_parallel_enhanced(&data, method, &config);
                same_as(&matrix.expect("a matrix"), pair);
            }
            if method != "kendall" {
                same_as(
                    &corrcoef_parallel_simd(&data, method).expect("a matrix"),
                    pair,
                );
            }
        }
        let batch = simd_spearman_correlation_batch(&data.column(0), &data).expect("a batch");
        for (j, r) in batch.iter().enumerate() {
            let want = spearman_r(&data.column(0), &data.column(j)).expect("a correlation");
            assert!((r - want).abs() < 1e-15);
        }
    }

    #[test]
    fn constant_columns_have_no_correlation() {
        let mut data = columns();
        data.column_mut(2).fill(0.1);
        let data = data.view();
        for (matrix, diagonal) in [
            (corrcoef_matrix_simd(&data), false),
            (corrcoef_parallel_simd(&data, "pearson"), true),
            (corrcoef_parallel_simd(&data, "spearman"), true),
        ] {
            for ((i, j), r) in matrix.expect("a matrix").indexed_iter() {
                let undefined = (i == 2 || j == 2) && !(diagonal && i == j);
                assert_eq!(r.is_nan(), undefined, "{i} {j}: {r}");
            }
        }
        assert!(refusal(simd_pearson_correlation_matrix(&data)).contains("zero variance"));
        let refused = corrcoef_parallel_enhanced(&data, "pearson", &in_parts());
        assert!(refusal(refused).contains("zero variance"));
        assert!(
            refusal(simd_spearman_correlation_batch(&data.column(0), &data))
                .contains("zero variance")
        );
    }

    #[test]
    fn refused_as_before() {
        let (two, three, none) = (
            array![1.0, 2.0],
            array![1.0, 3.0, 2.0],
            Array1::<f64>::zeros(0),
        );
        let (two, three, none) = (two.view(), three.view(), none.view());
        let pairs: [Pair; 5] = [
            |x, y| pearson_r_simd(x, y),
            |x, y| pearson_r_simd_enhanced(x, y),
            |x, y| spearman_r_simd(x, y),
            |x, y| correlation_simd_enhanced(x, y),
            |x, y| correlation_ultra_simd(x, y),
        ];
        for pair in pairs {
            assert!(refusal(pair(&two, &three)).contains("length"));
            assert!(refusal(pair(&none, &none)).contains("empty"));
            let r = pair(&two, &two).expect("a line");
            assert!((r - 1.0).abs() < 1e-15);
        }
        for pair in &pairs[3..] {
            assert!(refusal(pair(&none, &two)).contains("empty"));
            assert!(refusal(pair(&two, &none)).contains("empty"));
        }

        let z = columns();
        let partial = |x, y, rows| {
            refusal(partial_correlation_simd(
                &x,
                &y,
                &z.view().split_at(Axis(0), rows).0,
            ))
        };
        for message in [partial(two, three, 2), partial(three, three, 2)] {
            assert!(message.contains("compatible dimensions"), "{message}");
        }

        let empty = Array2::<f64>::zeros((0, 2));
        let batch = |x, ys: &Array2<f64>| refusal(simd_spearman_correlation_batch(x, &ys.view()));
        assert!(batch(&none, &empty).contains("must not be empty"));
        assert!(batch(&two, &columns()).contains("Number of rows"));
        assert!(batch(&two, &Array2::zeros((2, 0))).contains("at least one column"));
    }

    #[test]
    fn matrices_refused_as_before() {
        let shape =
            |rows, columns| Array2::from_shape_fn((rows, columns), |(i, j)| (i * (j + 1)) as f64);
        let config = ParallelCorrelationConfig::default();
        let one_row = shape(1, 2);
        assert!(
            refusal(simd_pearson_correlation_matrix(&one_row.view())).contains("2 observations")
        );
        assert!(refusal(corrcoef_matrix_simd(&one_row.view())).contains("2 samples"));
        assert!(
            refusal(corrcoef_parallel_simd(&one_row.view(), "pearson")).contains("2 observations")
        );
        let one_column = shape(2, 1);
        assert!(
            refusal(simd_pearson_correlation_matrix(&one_column.view())).contains("2 variables")
        );
        // One column has no pair, even if it is constant.
        let alone =
            corrcoef_parallel_enhanced(&Array2::<f64>::zeros((2, 1)).view(), "pearson", &config);
        assert_eq!(alone.expect("a matrix"), array![[1.0]]);
        for empty in [shape(0, 2), shape(2, 0)] {
            let refused = corrcoef_parallel_enhanced(&empty.view(), "pearson", &config);
            assert!(refusal(refused).contains("cannot be empty"));
        }

        let line = shape(2, 2);
        let line = line.view();
        for matrix in [
            simd_pearson_correlation_matrix(&line),
            corrcoef_matrix_simd(&line),
            corrcoef_parallel_simd(&line, "pearson"),
            corrcoef_parallel_enhanced(&line, "pearson", &config),
        ] {
            assert_eq!(matrix.expect("a matrix"), array![[1.0, 1.0], [1.0, 1.0]]);
        }
        let unknown = "Method must be";
        assert!(refusal(corrcoef_parallel_simd(&line, "kendall")).contains(unknown));
        assert!(refusal(corrcoef_parallel_enhanced(&line, "tau", &config)).contains(unknown));
        let mut gap = columns();
        gap[[3, 1]] = f64::NAN;
        let refused = corrcoef_parallel_enhanced(&gap.view(), "pearson", &config);
        assert!(refusal(refused).contains("non-finite"));
    }

    /// Two controls: the residuals of a plane, not of a line through the origin.
    #[test]
    fn two_controls() {
        let data = columns();
        let (x, y) = (data.column(0), data.column(1));
        let controls: ArrayView2<f64> = data.view().split_at(Axis(1), 4).1;
        let r = partial_correlation_simd(&x, &y, &controls).expect("a correlation");
        assert!((r - 0.637_537_632_836_581).abs() < 1e-14, "{r:?}");
    }

    #[test]
    fn no_quantile_beside_nan() {
        for (n, place) in [(6, 0), (6, 5), (30, 13)] {
            let mut x = Array1::from_shape_fn(n, |i| (i * 7 % n) as f64);
            x[place] = f64::NAN;
            assert!(iqr(&x.view(), None).expect("a range").is_nan());
            assert!(silverman_bandwidth(&x.to_vec()).is_nan());
            let range = iqr_simd(&mut x.clone().view_mut(), 1.5, "linear", false);
            assert!(range.expect("a range").is_nan());
            let quantile = quantile_simd(&mut x.view_mut(), 0.0, "linear");
            assert!(quantile.expect("a quantile").is_nan());
        }
    }
}
