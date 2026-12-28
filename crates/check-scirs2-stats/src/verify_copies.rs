//! The other names of the correlations of the released scirs2-stats, and its rank tests beside a value that is not a
//! number.

use std::time::Duration;

use harness::{Check, Expected, FunctionResult};
use scirs2_core::ndarray::Axis;
use scirs2_stats::simd_enhanced_core::{correlation_simd_enhanced, correlation_ultra_simd};
use scirs2_stats::{
    corrcoef_matrix_simd, corrcoef_parallel_enhanced, corrcoef_parallel_simd,
    correlation_matrix_parallel_advanced, kendalltau, kruskal_wallis, kruskal_wallis_h, ks_2samp,
    mann_whitney, mann_whitney_u, nonparametric, partial_correlation_simd, pearson_r_simd,
    pearson_r_simd_enhanced, simd_pearson_correlation_matrix, simd_spearman_correlation_batch,
    spearman_r_simd, spearmanr, wilcoxon, wilcoxon_signed_rank,
};

use crate::correlation_copies::{
    coefficients, given_control, in_parts, of_columns, of_two, test_of_two,
};
use crate::expected;
use crate::more_tests::named;

/// For endless loops: a test of 25 pairs takes microseconds.
const TIME_LIMIT: Duration = Duration::from_secs(2);

pub(crate) fn correlations() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_stats::pearson_r_simd",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| of_two(p, pearson_r_simd)),
        Check {
            function: "scirs2_stats::pearson_r_simd",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, pearson_r_simd)
        }),
        Check {
            function: "scirs2_stats::pearson_r_simd_enhanced",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_two(p, pearson_r_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats::pearson_r_simd_enhanced",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, pearson_r_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats::simd_enhanced_core::correlation_simd_enhanced",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRELATION_SIMD_ENHANCED,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_two(p, correlation_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats::simd_enhanced_core::correlation_simd_enhanced",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRELATION_SIMD_ENHANCED_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, correlation_simd_enhanced)
        }),
        Check {
            function: "scirs2_stats::simd_enhanced_core::correlation_ultra_simd",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRELATION_SIMD_ENHANCED,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_two(p, correlation_ultra_simd)
        }),
        Check {
            function: "scirs2_stats::simd_enhanced_core::correlation_ultra_simd",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRELATION_SIMD_ENHANCED_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_two(p, correlation_ultra_simd)
        }),
        Check {
            function: "scirs2_stats::simd_pearson_correlation_matrix",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::SIMD_PEARSON_CORRELATION_MATRIX,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| simd_pearson_correlation_matrix(&m))
        }),
        Check {
            function: "scirs2_stats::simd_pearson_correlation_matrix",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| simd_pearson_correlation_matrix(&m))
        }),
        Check {
            function: "scirs2_stats::corrcoef_matrix_simd",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRCOEF_MATRIX_SIMD,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| corrcoef_matrix_simd(&m))
        }),
        Check {
            function: "scirs2_stats::corrcoef_matrix_simd",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| corrcoef_matrix_simd(&m))
        }),
        Check {
            function: "scirs2_stats::corrcoef_parallel_simd",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRCOEF_MATRIX_SIMD,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| corrcoef_parallel_simd(&m, "pearson"))
        }),
        Check {
            function: "scirs2_stats::corrcoef_parallel_simd",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| corrcoef_parallel_simd(&m, "pearson"))
        }),
        Check {
            function: "scirs2_stats::corrcoef_parallel_enhanced",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRCOEF_MATRIX_SIMD,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| {
                corrcoef_parallel_enhanced(&m, "pearson", &in_parts())
            })
        }),
        Check {
            function: "scirs2_stats::corrcoef_parallel_enhanced",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| {
                corrcoef_parallel_enhanced(&m, "pearson", &in_parts())
            })
        }),
        Check {
            function: "scirs2_stats::correlation_matrix_parallel_advanced",
            dataset: "pearsonr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::CORRELATION_MATRIX_PARALLEL_ADVANCED,
            }],
        }
        .run_on(coefficients("pearsonr"), |p| {
            of_columns(p, |m| correlation_matrix_parallel_advanced(&m))
        }),
        Check {
            function: "scirs2_stats::correlation_matrix_parallel_advanced",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PEARSON_R_SIMD_OFFSET,
            }],
        }
        .run_on(coefficients("pearsonr_offset"), |p| {
            of_columns(p, |m| correlation_matrix_parallel_advanced(&m))
        }),
        Check {
            function: "scirs2_stats::spearman_r_simd",
            dataset: "spearmanr",
            expected: &[],
        }
        .run_on(coefficients("spearmanr"), |p| of_two(p, spearman_r_simd)),
        Check {
            function: "scirs2_stats::simd_spearman_correlation_batch",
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
            function: "scirs2_stats::partial_correlation_simd",
            dataset: "partial_corr",
            expected: &[Expected {
                finding: "320-scirs2-stats-correlation-copies",
                points: expected::PARTIAL_CORRELATION_SIMD,
            }],
        }
        .run_on(coefficients("partial_corr"), |p| {
            given_control(p, partial_correlation_simd)
        }),
    ]
}

pub(crate) fn undefined_tests() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_stats::spearmanr",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| spearmanr(x, y, "two-sided"))),
        Check {
            function: "scirs2_stats::kendalltau",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| kendalltau(x, y, "b", "two-sided"))),
        Check {
            function: "scirs2_stats::wilcoxon",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| wilcoxon(x, y, "wilcox", true))),
        Check {
            function: "scirs2_stats::wilcoxon_signed_rank",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| {
            test_of_two(p, |x, y| {
                named(wilcoxon_signed_rank(x, y, "two-sided", true))
            })
        }),
        Check {
            function: "scirs2_stats::mann_whitney",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| mann_whitney(x, y, "two-sided", true))),
        Check {
            function: "scirs2_stats::mann_whitney_u",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| named(mann_whitney_u(x, y, "two-sided", true)))),
        Check {
            function: "scirs2_stats::ks_2samp",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| ks_2samp(x, y, "two-sided"))),
        Check {
            function: "scirs2_stats::kruskal_wallis",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| kruskal_wallis(&[*x, *y]))),
        Check {
            function: "scirs2_stats::kruskal_wallis_h",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run(|p| test_of_two(p, |x, y| named(kruskal_wallis_h(&[*x, *y])))),
    ]
}

/// Never returns, unless the sort panics.
pub(crate) fn endless() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_stats::nonparametric::ks_2samp",
            dataset: "rank_tests_nan",
            expected: &[Expected {
                finding: "319-scirs2-stats-nan-order",
                points: expected::NAN_IN_RANK_TESTS,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            test_of_two(p, |x, y| named(nonparametric::ks_2samp(x, y, "two-sided")))
        }),
    ]
}
