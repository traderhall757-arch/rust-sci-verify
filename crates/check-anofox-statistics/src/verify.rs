use anofox_statistics::categorical::chisq_goodness_of_fit;
use anofox_statistics::rank;
use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};

use crate::calls::{
    RELEASE, chosen_method, signed_rank_points, statistic_and_p_value, two_sided, without_df,
};
use crate::expected;

/// The chisquare points with ddof 0: the crate always takes k - 1 degrees of freedom.
fn without_ddof() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "chisquare").unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("ddof") == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points with ddof 0, {} of them: the crate always takes k - 1 degrees of freedom. The \
         full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The goodness-of-fit test, with the expected frequencies as the proportions the crate takes.
fn goodness_of_fit(p: &Point) -> Outcome {
    let observed = &p.inputs["f_obs"];
    let total: f64 = observed.iter().sum();
    let props: Vec<f64> = p.inputs["f_exp"].iter().map(|e| e / total).collect();
    // Whole numbers up to 1e6 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let counts: Vec<usize> = observed.iter().map(|v| *v as usize).collect();
    statistic_and_p_value(
        chisq_goodness_of_fit(&counts, Some(&props)).map(|r| (r.statistic, r.p_value)),
    )
}

/// The points of the `rankdata` dataset with average ranks for ties, the
/// crate's only method. The report counts only these points, and its grid line says so.
fn average_ranks() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "rankdata").expect("rankdata");
    data.points.retain(|p| p.scalar("method") == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the rankdata grid with method 0 (average), {} of its points: the crate \
         has no other method. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

#[test]
fn anofox_statistics_matches_reference() {
    let results = [
        Check {
            function: "anofox_statistics::correlation::pearson",
            dataset: "pearsonr",
            expected: &[
                Expected {
                    finding: "088-anofox-statistics-correlation-p-value",
                    points: expected::PEARSON_LINE,
                },
                Expected {
                    finding: "169-anofox-statistics-pearson-scale",
                    points: expected::PEARSON_SCALE,
                },
                Expected {
                    finding: "170-anofox-statistics-correlation-constant",
                    points: expected::PEARSON_CONSTANT,
                },
            ],
        }
        .run_on(two_sided("pearsonr"), |p| RELEASE.pearson(p)),
        Check {
            function: "anofox_statistics::correlation::pearson",
            dataset: "pearsonr_near",
            expected: &[Expected {
                finding: "088-anofox-statistics-correlation-p-value",
                points: expected::PEARSON_NEAR,
            }],
        }
        .run(|p| RELEASE.pearson_p_value(p)),
        Check {
            function: "anofox_statistics::correlation::spearman",
            dataset: "spearmanr",
            expected: &[
                Expected {
                    finding: "088-anofox-statistics-correlation-p-value",
                    points: expected::SPEARMAN_SWAPPED,
                },
                Expected {
                    finding: "170-anofox-statistics-correlation-constant",
                    points: expected::SPEARMAN_CONSTANT,
                },
            ],
        }
        .run_on(two_sided("spearmanr"), |p| RELEASE.spearman(p)),
        Check {
            function: "anofox_statistics::correlation::kendall",
            dataset: "kendalltau",
            expected: &[
                Expected {
                    finding: "100-anofox-statistics-kendall-p-value",
                    points: expected::KENDALL,
                },
                Expected {
                    finding: "170-anofox-statistics-correlation-constant",
                    points: expected::KENDALL_CONSTANT,
                },
            ],
        }
        .run_on(two_sided("kendalltau"), |p| RELEASE.kendall(p)),
        Check {
            function: "anofox_statistics::correlation::kendall",
            dataset: "kendalltau_long",
            expected: &[Expected {
                finding: "100-anofox-statistics-kendall-p-value",
                points: expected::KENDALL_LONG,
            }],
        }
        .run(|p| RELEASE.kendall_long(p)),
        Check {
            function: "anofox_statistics::categorical::chisq_test",
            dataset: "chi2_contingency",
            expected: &[
                Expected {
                    finding: "120-anofox-statistics-chisq-yates",
                    points: expected::CHISQ_YATES,
                },
                Expected {
                    finding: "184-anofox-statistics-undefined-tests",
                    points: expected::CHISQ_EMPTY,
                },
            ],
        }
        .run(|p| RELEASE.chisq(p)),
        Check {
            function: "anofox_statistics::categorical::chisq_test",
            dataset: "chi2_contingency_near",
            expected: &[
                Expected {
                    finding: "120-anofox-statistics-chisq-yates",
                    points: expected::CHISQ_YATES_NEAR,
                },
                Expected {
                    finding: "186-anofox-statistics-chisq-near-independence",
                    points: expected::CHISQ_NEAR,
                },
            ],
        }
        .run(|p| RELEASE.chisq(p)),
        Check {
            function: "anofox_statistics::t_test",
            dataset: "ttest_ind",
            expected: &[
                Expected {
                    finding: "105-anofox-statistics-t-test",
                    points: expected::T_TEST_LONG,
                },
                Expected {
                    finding: "183-anofox-statistics-t-test-size",
                    points: expected::T_TEST_SIZE,
                },
            ],
        }
        .run(|p| RELEASE.two_sample_t(p)),
        Check {
            function: "anofox_statistics::t_test",
            dataset: "ttest_ind_offset",
            expected: &[Expected {
                finding: "185-anofox-statistics-t-test-offset",
                points: expected::T_TEST_OFFSET,
            }],
        }
        .run(|p| RELEASE.two_sample_t(p)),
        Check {
            function: "anofox_statistics::t_test",
            dataset: "ttest_ind_constant",
            expected: &[Expected {
                finding: "184-anofox-statistics-undefined-tests",
                points: expected::T_TEST_CONSTANT,
            }],
        }
        .run(|p| without_df(RELEASE.two_sample_t(p))),
        Check {
            function: "anofox_statistics::t_test (confidence interval)",
            dataset: "ttest_ind_ci",
            expected: &[Expected {
                finding: "105-anofox-statistics-t-test",
                points: expected::T_TEST_LIMITS,
            }],
        }
        .run(|p| RELEASE.two_sample_interval(p)),
        Check {
            function: "anofox_statistics::wilcoxon_signed_rank",
            dataset: "wilcoxon",
            expected: &[
                Expected {
                    finding: "119-anofox-statistics-wilcoxon",
                    points: expected::WILCOXON_NORMAL,
                },
                Expected {
                    finding: "184-anofox-statistics-undefined-tests",
                    points: expected::WILCOXON_NO_DIFFERENCE,
                },
            ],
        }
        .run_on(signed_rank_points(), |p| RELEASE.signed_rank(p)),
        Check {
            function: "anofox_statistics::ptukey (upper tail)",
            dataset: "studentized_range_sf",
            expected: &[
                Expected {
                    finding: "122-anofox-statistics-tukey-distribution",
                    points: expected::PTUKEY,
                },
                Expected {
                    finding: "204-anofox-statistics-tukey-one-df",
                    points: expected::PTUKEY_ONE_DF,
                },
            ],
        }
        .run(|p| RELEASE.studentized_range(p)),
        Check {
            function: "anofox_statistics::qtukey",
            dataset: "studentized_range_ppf",
            expected: &[
                Expected {
                    finding: "122-anofox-statistics-tukey-distribution",
                    points: expected::QTUKEY,
                },
                Expected {
                    finding: "204-anofox-statistics-tukey-one-df",
                    points: expected::QTUKEY_ONE_DF,
                },
            ],
        }
        .run(|p| RELEASE.studentized_range_quantile(p)),
        Check {
            function: "anofox_statistics::t_test_one_sample",
            dataset: "ttest_1samp",
            expected: &[],
        }
        .run(|p| RELEASE.one_sample_t(p)),
        Check {
            function: "anofox_statistics::categorical::chisq_goodness_of_fit",
            dataset: "chisquare",
            expected: &[],
        }
        .run_on(without_ddof(), goodness_of_fit),
        Check {
            function: "anofox_statistics::mann_whitney_u",
            dataset: "mannwhitneyu",
            expected: &[Expected {
                finding: "119-anofox-statistics-wilcoxon",
                points: expected::MANN_WHITNEY,
            }],
        }
        .run_on(chosen_method(), |p| RELEASE.mann_whitney(p)),
        Check {
            function: "anofox_statistics::correlation::pearson (confidence interval)",
            dataset: "pearsonr_ci",
            expected: &[Expected {
                finding: "335-anofox-statistics-correlation-interval",
                points: expected::PEARSON_LIMITS,
            }],
        }
        .run(|p| RELEASE.pearson_interval(p)),
        Check {
            function: "anofox_statistics::categorical::chisq_test",
            dataset: "chi2_contingency_tiny",
            expected: &[Expected {
                finding: "186-anofox-statistics-chisq-near-independence",
                points: expected::CHISQ_TINY,
            }],
        }
        .run(|p| RELEASE.chisq(p)),
        Check {
            function: "anofox_statistics::t_test_one_sample",
            dataset: "ttest_1samp_wide",
            expected: &[Expected {
                finding: "334-anofox-statistics-t-test-one-sample",
                points: expected::ONE_SAMPLE_WIDE,
            }],
        }
        .run(|p| RELEASE.one_sample_two_sided(p)),
        Check {
            function: "anofox_statistics::t_test (paired)",
            dataset: "ttest_1samp_wide",
            expected: &[Expected {
                finding: "334-anofox-statistics-t-test-one-sample",
                points: expected::PAIRED_WIDE,
            }],
        }
        .run(|p| RELEASE.paired_t(p)),
        Check {
            function: "anofox_statistics::t_test_one_sample",
            dataset: "ttest_1samp_constant",
            expected: &[
                Expected {
                    finding: "184-anofox-statistics-undefined-tests",
                    points: expected::ONE_SAMPLE_UNDEFINED,
                },
                Expected {
                    finding: "334-anofox-statistics-t-test-one-sample",
                    points: expected::ONE_SAMPLE_CONSTANT,
                },
            ],
        }
        .run(|p| RELEASE.one_sample_p_value(p)),
        Check {
            function: "anofox_statistics::t_test (paired)",
            dataset: "ttest_1samp_constant",
            expected: &[Expected {
                finding: "334-anofox-statistics-t-test-one-sample",
                points: expected::PAIRED_CONSTANT,
            }],
        }
        .run(|p| RELEASE.paired_p_value(p)),
        Check {
            function: "anofox_statistics::mann_whitney_u",
            dataset: "mannwhitneyu_tied",
            expected: &[Expected {
                finding: "184-anofox-statistics-undefined-tests",
                points: expected::MANN_WHITNEY_TIED,
            }],
        }
        .run(|p| RELEASE.mann_whitney_p_value(p)),
        Check {
            function: "anofox_statistics::rank",
            dataset: "rankdata",
            expected: &[],
        }
        .run_on(average_ranks(), |p| match rank(&p.inputs["x"]) {
            Ok(ranks) => Outcome::Value(vec![ranks]),
            Err(e) => Outcome::Error(e.to_string()),
        }),
    ];
    finish("anofox-statistics", &results);
}
