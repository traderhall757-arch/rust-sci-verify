//! The fix in `fixes/anofox-statistics/` (`anofox_statistics_fix`) on the same data as anofox-statistics.

use harness::{Check, FunctionResult, finish};

use crate::calls::{FIX, chosen_method, signed_rank_points, two_sided, without_df};

/// The largest error of a result.
fn worst(result: &FunctionResult) -> f64 {
    result.points.iter().map(|p| p.error).fold(0.0, f64::max)
}

/// Every point passes, and no error is above the bound of its result, which is far below the
/// tolerances of the datasets.
#[test]
fn anofox_statistics_fix_matches_reference() {
    let results = [
        Check {
            function: "anofox_statistics_fix::pearson",
            dataset: "pearsonr",
            expected: &[],
        }
        .run_on(two_sided("pearsonr"), |p| FIX.pearson(p)),
        Check {
            function: "anofox_statistics_fix::pearson",
            dataset: "pearsonr_near",
            expected: &[],
        }
        .run(|p| FIX.pearson_p_value(p)),
        Check {
            function: "anofox_statistics_fix::pearson (confidence interval)",
            dataset: "pearsonr_ci",
            expected: &[],
        }
        .run(|p| FIX.pearson_interval(p)),
        Check {
            function: "anofox_statistics_fix::spearman",
            dataset: "spearmanr",
            expected: &[],
        }
        .run_on(two_sided("spearmanr"), |p| FIX.spearman(p)),
        Check {
            function: "anofox_statistics_fix::kendall",
            dataset: "kendalltau",
            expected: &[],
        }
        .run_on(two_sided("kendalltau"), |p| FIX.kendall(p)),
        Check {
            function: "anofox_statistics_fix::kendall",
            dataset: "kendalltau_long",
            expected: &[],
        }
        .run(|p| FIX.kendall_long(p)),
        Check {
            function: "anofox_statistics_fix::chisq_test",
            dataset: "chi2_contingency",
            expected: &[],
        }
        .run(|p| FIX.chisq(p)),
        Check {
            function: "anofox_statistics_fix::chisq_test",
            dataset: "chi2_contingency_near",
            expected: &[],
        }
        .run(|p| FIX.chisq(p)),
        Check {
            function: "anofox_statistics_fix::chisq_test",
            dataset: "chi2_contingency_tiny",
            expected: &[],
        }
        .run(|p| FIX.chisq(p)),
        Check {
            function: "anofox_statistics_fix::t_test",
            dataset: "ttest_ind",
            expected: &[],
        }
        .run(|p| FIX.two_sample_t(p)),
        Check {
            function: "anofox_statistics_fix::t_test",
            dataset: "ttest_ind_offset",
            expected: &[],
        }
        .run(|p| FIX.two_sample_t(p)),
        Check {
            function: "anofox_statistics_fix::t_test",
            dataset: "ttest_ind_constant",
            expected: &[],
        }
        .run(|p| without_df(FIX.two_sample_t(p))),
        Check {
            function: "anofox_statistics_fix::t_test (confidence interval)",
            dataset: "ttest_ind_ci",
            expected: &[],
        }
        .run(|p| FIX.two_sample_interval(p)),
        Check {
            function: "anofox_statistics_fix::t_test_one_sample",
            dataset: "ttest_1samp",
            expected: &[],
        }
        .run(|p| FIX.one_sample_t(p)),
        Check {
            function: "anofox_statistics_fix::t_test_one_sample",
            dataset: "ttest_1samp_wide",
            expected: &[],
        }
        .run(|p| FIX.one_sample_two_sided(p)),
        Check {
            function: "anofox_statistics_fix::t_test_one_sample",
            dataset: "ttest_1samp_constant",
            expected: &[],
        }
        .run(|p| FIX.one_sample_p_value(p)),
        Check {
            function: "anofox_statistics_fix::t_test (paired)",
            dataset: "ttest_1samp_wide",
            expected: &[],
        }
        .run(|p| FIX.paired_t(p)),
        Check {
            function: "anofox_statistics_fix::t_test (paired)",
            dataset: "ttest_1samp_constant",
            expected: &[],
        }
        .run(|p| FIX.paired_p_value(p)),
        Check {
            function: "anofox_statistics_fix::wilcoxon_signed_rank",
            dataset: "wilcoxon",
            expected: &[],
        }
        .run_on(signed_rank_points(), |p| FIX.signed_rank(p)),
        Check {
            function: "anofox_statistics_fix::mann_whitney_u",
            dataset: "mannwhitneyu",
            expected: &[],
        }
        .run_on(chosen_method(), |p| FIX.mann_whitney(p)),
        Check {
            function: "anofox_statistics_fix::mann_whitney_u",
            dataset: "mannwhitneyu_tied",
            expected: &[],
        }
        .run(|p| FIX.mann_whitney_p_value(p)),
        Check {
            function: "anofox_statistics_fix::ptukey",
            dataset: "studentized_range_sf",
            expected: &[],
        }
        .run(|p| FIX.studentized_range(p)),
        Check {
            function: "anofox_statistics_fix::qtukey",
            dataset: "studentized_range_ppf",
            expected: &[],
        }
        .run(|p| FIX.studentized_range_quantile(p)),
    ];
    finish("anofox-statistics-fix", &results);
    let bounds = [
        7.7e-15, 1.8e-14, 1.3e-13, 1.0e-14, 3.8e-15, 1.1e-14, 3.8e-14, 4.7e-16, 2.3e-16, 1.8e-14,
        1.1e-14, 0.0, 2.3e-13, 8.0e-14, 2.9e-15, 0.0, 2.9e-15, 0.0, 3.2e-15, 2.4e-15, 0.0, 4.4e-14,
        6.1e-15,
    ];
    assert_eq!(results.len(), bounds.len());
    for (result, bound) in results.iter().zip(bounds) {
        let (error, call) = (worst(result), &result.check);
        println!("{} on {}: {error:e}", call.function, call.dataset);
        assert!(error <= bound, "{}: {error:e}", call.function);
    }
}
