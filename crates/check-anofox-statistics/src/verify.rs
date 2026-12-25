use anofox_statistics::categorical::{chisq_goodness_of_fit, chisq_test};
use anofox_statistics::correlation::{
    CorrelationResult, KendallVariant, kendall, pearson, spearman,
};
use anofox_statistics::{
    Alternative, TTestKind, TTestResult, mann_whitney_u, ptukey, qtukey, rank, t_test,
    t_test_one_sample, wilcoxon_signed_rank,
};
use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};

use crate::expected;

/// The two-sided points of a dataset: the crate's correlation tests take no
/// alternative. The report counts only these points, and its grid line says so.
fn two_sided(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{name}: {e}"));
    data.points.retain(|p| p.scalar("alternative") == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the two-sided points of the {name} grid (alternative 0), {} of its points: the crate \
         has no one-sided test. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

fn coefficient_and_pvalue(r: anofox_statistics::Result<CorrelationResult>) -> Outcome {
    match r {
        Ok(r) => Outcome::Value(vec![vec![r.estimate], vec![r.p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn alternative(p: &Point) -> Alternative {
    match p.scalar("alternative") {
        a if a < 0.0 => Alternative::Less,
        a if a > 0.0 => Alternative::Greater,
        _ => Alternative::TwoSided,
    }
}

/// A test of independence on the point's table of counts.
fn chisq(p: &Point) -> Outcome {
    // Counts and the number of columns are whole numbers below 2^53 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let table: Vec<Vec<usize>> = p.inputs["table"]
        .chunks(p.scalar("columns") as usize)
        .map(|row| row.iter().map(|v| *v as usize).collect())
        .collect();
    match chisq_test(&table, p.scalar("correction") > 0.5) {
        Ok(r) => Outcome::Value(vec![vec![r.statistic], vec![r.p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The two-sample t-test on the point's patterns, each repeated `repeats` times.
fn two_samples(
    p: &Point,
    alternative: Alternative,
    level: Option<f64>,
) -> anofox_statistics::Result<TTestResult> {
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let [x, y] = ["x", "y"].map(|k| p.inputs[k].repeat(p.scalar("repeats") as usize));
    let kind = if p.scalar("equal_var") > 0.5 {
        TTestKind::Student
    } else {
        TTestKind::Welch
    };
    t_test(&x, &y, kind, alternative, 0.0, level)
}

fn ttest(p: &Point) -> Outcome {
    match two_samples(p, alternative(p), None) {
        Ok(r) => Outcome::Value([r.statistic, r.df, r.p_value].map(|v| vec![v]).to_vec()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The wilcoxon points without zeros or with zeros left out (`zero_method` 0), the only way the
/// crate treats them, and without the output `w_min`: the crate returns W+, as R does.
fn signed_rank_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "wilcoxon").unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("zero_method") == 0.0);
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "w_min");
    data.header.grid = format!(
        "the points with zero_method 0, {} of them, without the output w_min: the crate always \
         leaves zeros out and returns W+. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

fn signed_rank(p: &Point) -> Outcome {
    let d = &p.inputs["d"];
    let method = p.scalar("method");
    let zeros = vec![0.0; d.len()];
    // 1: exact, 2: normal approximation with the continuity correction, 3: without it.
    let (correction, exact) = ((1.5..2.5).contains(&method), method < 1.5);
    match wilcoxon_signed_rank(d, &zeros, alternative(p), correction, exact, None, None) {
        Ok(r) => Outcome::Value(vec![vec![r.statistic], vec![r.p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The outcome of a t-test without its second output, the degrees of freedom.
fn without_df(outcome: Outcome) -> Outcome {
    match outcome {
        Outcome::Value(mut v) => {
            v.remove(1);
            Outcome::Value(v)
        }
        other => other,
    }
}

/// A statistic and its p-value, or the test's error.
fn statistic_and_p_value(r: anofox_statistics::Result<(f64, f64)>) -> Outcome {
    match r {
        Ok((statistic, p_value)) => Outcome::Value(vec![vec![statistic], vec![p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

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

/// The mannwhitneyu points whose method is chosen (1 to 3): the crate has no automatic choice.
fn chosen_method() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "mannwhitneyu").unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("method") > 0.5);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points with methods 1 to 3, {} of them: the crate does not choose the method itself. \
         The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

fn mann_whitney(p: &Point) -> Outcome {
    let [x, y] = ["x", "y"].map(|k| &p.inputs[k]);
    let method = p.scalar("method");
    // 1: exact, 2: normal approximation with the continuity correction, 3: without it.
    let (correction, exact) = ((1.5..2.5).contains(&method), method < 1.5);
    let r = mann_whitney_u(x, y, alternative(p), correction, exact, None, None);
    statistic_and_p_value(r.map(|r| (r.statistic, r.p_value)))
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

/// The samples of `kendalltau_long`, each repeated.
#[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn long_samples(p: &Point) -> [Vec<f64>; 2] {
    ["x", "y"].map(|k| p.inputs[k].repeat(p.scalar("repeats") as usize)) // a whole number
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
        .run_on(two_sided("pearsonr"), |p| {
            coefficient_and_pvalue(pearson(&p.inputs["x"], &p.inputs["y"], None))
        }),
        Check {
            function: "anofox_statistics::correlation::pearson",
            dataset: "pearsonr_near",
            expected: &[Expected {
                finding: "088-anofox-statistics-correlation-p-value",
                points: expected::PEARSON_NEAR,
            }],
        }
        .run(|p| match pearson(&p.inputs["x"], &p.inputs["y"], None) {
            Ok(r) => Outcome::scalar(r.p_value),
            Err(e) => Outcome::Error(e.to_string()),
        }),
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
        .run_on(two_sided("spearmanr"), |p| {
            coefficient_and_pvalue(spearman(&p.inputs["x"], &p.inputs["y"], None))
        }),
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
        .run_on(two_sided("kendalltau"), |p| {
            let variant = if p.scalar("variant") > 0.5 {
                KendallVariant::TauC
            } else {
                KendallVariant::TauB
            };
            coefficient_and_pvalue(kendall(&p.inputs["x"], &p.inputs["y"], variant))
        }),
        Check {
            function: "anofox_statistics::correlation::kendall",
            dataset: "kendalltau_long",
            expected: &[Expected {
                finding: "100-anofox-statistics-kendall-p-value",
                points: expected::KENDALL_LONG,
            }],
        }
        .run(|p| {
            let [x, y] = long_samples(p);
            coefficient_and_pvalue(kendall(&x, &y, KendallVariant::TauB))
        }),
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
        .run(chisq),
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
        .run(chisq),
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
        .run(ttest),
        Check {
            function: "anofox_statistics::t_test",
            dataset: "ttest_ind_offset",
            expected: &[Expected {
                finding: "185-anofox-statistics-t-test-offset",
                points: expected::T_TEST_OFFSET,
            }],
        }
        .run(ttest),
        Check {
            function: "anofox_statistics::t_test",
            dataset: "ttest_ind_constant",
            expected: &[Expected {
                finding: "184-anofox-statistics-undefined-tests",
                points: expected::T_TEST_CONSTANT,
            }],
        }
        .run(|p| without_df(ttest(p))),
        Check {
            function: "anofox_statistics::t_test (confidence interval)",
            dataset: "ttest_ind_ci",
            expected: &[Expected {
                finding: "105-anofox-statistics-t-test",
                points: expected::T_TEST_LIMITS,
            }],
        }
        .run(|p| {
            match two_samples(p, Alternative::TwoSided, Some(p.scalar("level"))).map(|r| r.conf_int)
            {
                Ok(Some(ci)) => Outcome::Value(vec![vec![ci.lower], vec![ci.upper]]),
                Ok(None) => Outcome::Error("no interval".to_string()),
                Err(e) => Outcome::Error(e.to_string()),
            }
        }),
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
        .run_on(signed_rank_points(), signed_rank),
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
        .run(|p| {
            let [q, k, df] = ["q", "k", "df"].map(|name| p.scalar(name));
            Outcome::scalar(ptukey(q, k, df, 1.0, false))
        }),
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
        .run(|p| {
            let [level, k, df] = ["p", "k", "df"].map(|name| p.scalar(name));
            Outcome::scalar(qtukey(level, k, df, 1.0, true))
        }),
        Check {
            function: "anofox_statistics::t_test_one_sample",
            dataset: "ttest_1samp",
            expected: &[],
        }
        .run(|p| {
            let r = t_test_one_sample(&p.inputs["x"], alternative(p), p.scalar("mu"), None);
            statistic_and_p_value(r.map(|r| (r.statistic, r.p_value)))
        }),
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
        .run_on(chosen_method(), mann_whitney),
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
