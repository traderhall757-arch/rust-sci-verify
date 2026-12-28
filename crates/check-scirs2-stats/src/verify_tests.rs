//! The tests and distributions of the released scirs2-stats that the sixth patch in `fixes/scirs2-stats/` is about:
//! F, the quantiles of Student's t, and the tests with chi-squared p-values.

use std::time::Duration;

use harness::{Check, Expected, FunctionResult, Outcome, Point};
use scirs2_core::ndarray::ArrayView1;
use scirs2_stats::causal::conditional_independence::{ConditionalIndependenceTest, GSquaredTest};
use scirs2_stats::distributions::{F, StudentT};
use scirs2_stats::error::StatsResult;
use scirs2_stats::panel::HausmanTest;
use scirs2_stats::survival::{KaplanMeier, LogRankTest};
use scirs2_stats::traits::ContinuousDistribution;
use scirs2_stats::{
    dagostino_k2, friedman, friedman_test, kruskal_wallis, kruskal_wallis_h, ks_2samp,
    nonparametric,
};

use crate::expected;
use crate::more_tests::{
    censored, groups, hausman, named, observations, observed_tables, one_sample_test, subjects,
    two_sample_ks, two_sided_ks, whole_degrees_of_freedom,
};
use crate::verify::scalar;

/// Every other call takes far less than a second.
const TIME_LIMIT: Duration = Duration::from_secs(1);

fn fisher(p: &Point, f: impl Fn(F<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(F::new(p.scalar("d1"), p.scalar("d2"), 0.0, 1.0).and_then(f))
}

fn student(p: &Point, f: impl Fn(StudentT<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(StudentT::new(p.scalar("df"), 0.0, 1.0).and_then(f))
}

/// The checks with a time limit are the last ones.
pub(crate) fn tests() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_stats::kruskal_wallis",
            dataset: "kruskal",
            expected: &[],
        }
        .run(|p| groups(p, |x| kruskal_wallis(x))),
        Check {
            function: "scirs2_stats::kruskal_wallis_h",
            dataset: "kruskal",
            expected: &[Expected {
                finding: "316-scirs2-stats-kruskal-friedman",
                points: expected::KRUSKAL_WALLIS_H,
            }],
        }
        .run(|p| groups(p, |x| named(kruskal_wallis_h(x)))),
        Check {
            function: "scirs2_stats::friedman",
            dataset: "friedmanchisquare",
            expected: &[Expected {
                finding: "316-scirs2-stats-kruskal-friedman",
                points: expected::FRIEDMAN,
            }],
        }
        .run(|p| subjects(p, |x| friedman(x))),
        Check {
            function: "scirs2_stats::friedman_test",
            dataset: "friedmanchisquare",
            expected: &[Expected {
                finding: "316-scirs2-stats-kruskal-friedman",
                points: expected::FRIEDMAN_TEST,
            }],
        }
        .run(|p| subjects(p, |x| named(friedman_test(x)))),
        Check {
            function: "scirs2_stats::dagostino_k2",
            dataset: "normaltest",
            expected: &[Expected {
                finding: "315-scirs2-stats-dagostino-k2",
                points: expected::DAGOSTINO_K2,
            }],
        }
        .run(|p| one_sample_test(p, |x| dagostino_k2(x))),
        Check {
            function: "scirs2_stats::survival::LogRankTest::compare_two_groups",
            dataset: "logrank",
            expected: &[Expected {
                finding: "313-scirs2-stats-log-rank",
                points: expected::LOG_RANK_TEST,
            }],
        }
        .run(|p| {
            censored(p, |[t1, t2], [e1, e2]| {
                let [t1, t2] = [t1, t2].map(ArrayView1::from);
                LogRankTest::compare_two_groups(t1, ArrayView1::from(e1), t2, ArrayView1::from(e2))
            })
        }),
        Check {
            function: "scirs2_stats::survival::KaplanMeier::log_rank_test",
            dataset: "logrank",
            expected: &[Expected {
                finding: "313-scirs2-stats-log-rank",
                points: expected::KAPLAN_MEIER_LOG_RANK,
            }],
        }
        .run(|p| {
            censored(p, |[t1, t2], [e1, e2]| {
                KaplanMeier::log_rank_test(t1, e1, t2, e2)
            })
        }),
        Check {
            function: "scirs2_stats::causal::GSquaredTest",
            dataset: "chi2_contingency_g",
            expected: &[Expected {
                finding: "314-scirs2-stats-conditional-g-test",
                points: expected::G_SQUARED_TEST,
            }],
        }
        .run_on(observed_tables(), |p| {
            observations(p, |data| GSquaredTest::new(0.05, 0).test(0, 1, &[], data))
        }),
        Check {
            function: "scirs2_stats::panel::HausmanTest::test",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "317-scirs2-stats-chi-square-p-values",
                points: expected::HAUSMAN_TEST,
            }],
        }
        .run_on(whole_degrees_of_freedom(), |p| {
            hausman(p, HausmanTest::test)
        }),
        Check {
            function: "scirs2_stats::ks_2samp",
            dataset: "ks_2samp",
            expected: &[Expected {
                finding: "318-scirs2-stats-ks-2samp",
                points: expected::KS_2SAMP,
            }],
        }
        .run_on(two_sided_ks(), |p| {
            two_sample_ks(p, ["less", "greater"], |x, y, a| ks_2samp(x, y, a))
        }),
        Check {
            function: "scirs2_stats::nonparametric::ks_2samp",
            dataset: "ks_2samp",
            expected: &[Expected {
                finding: "318-scirs2-stats-ks-2samp",
                points: expected::NONPARAMETRIC_KS_2SAMP,
            }],
        }
        .run_on(two_sided_ks(), |p| {
            two_sample_ks(p, ["greater", "less"], |x, y, a| {
                named(nonparametric::ks_2samp(x, y, a))
            })
        }),
        Check {
            function: "scirs2_stats::distributions::F::pdf",
            dataset: "f_pdf",
            expected: &[Expected {
                finding: "311-scirs2-stats-f-distribution",
                points: expected::F_PDF,
            }],
        }
        .run(|p| fisher(p, |d| Ok(d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::F::cdf",
            dataset: "f_cdf",
            expected: &[Expected {
                finding: "311-scirs2-stats-f-distribution",
                points: expected::F_CDF,
            }],
        }
        .run(|p| fisher(p, |d| Ok(d.cdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::F::sf",
            dataset: "f_sf",
            expected: &[Expected {
                finding: "311-scirs2-stats-f-distribution",
                points: expected::F_SF,
            }],
        }
        .run(|p| fisher(p, |d| Ok(d.sf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::F::ppf",
            dataset: "f_ppf",
            expected: &[Expected {
                finding: "311-scirs2-stats-f-distribution",
                points: expected::F_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| fisher(p, |d| d.ppf(p.scalar("p")))),
    ]
}

/// Checks in which a call of the release never returns.
pub(crate) fn endless() -> Vec<FunctionResult> {
    vec![
        Check {
            function: "scirs2_stats::distributions::StudentT::isf",
            dataset: "t_isf",
            expected: &[Expected {
                finding: "312-scirs2-stats-student-t-quantile",
                points: expected::STUDENT_T_ISF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| student(p, |d| d.isf(p.scalar("q")))),
        Check {
            function: "scirs2_stats::distributions::StudentT, ContinuousDistribution::ppf",
            dataset: "t_ppf",
            expected: &[Expected {
                finding: "312-scirs2-stats-student-t-quantile",
                points: expected::STUDENT_T_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            student(p, |d| ContinuousDistribution::ppf(&d, p.scalar("p")))
        }),
    ]
}
