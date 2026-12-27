//! The datasets' points as inputs of the hypothesis tests, for scirs2-stats and for its fix.

use harness::{Dataset, Outcome, Point, workspace_root};
use scirs2_core::ndarray::{Array1, Array2, ArrayView1, ArrayView2};
use scirs2_stats::error::StatsResult;
use scirs2_stats::nonparametric::NonparametricTestResult;
use scirs2_stats::tests::anova::AnovaResult;
use scirs2_stats::tests::chi2_test::ChiSquareResult;
use scirs2_stats::tests::ttest::{Alternative, TTestResult};

use crate::verify::{alternative, samples, scalar, statistic_and_pvalue};

type Sample<'a> = ArrayView1<'a, f64>;

/// The point's table of counts, as the crate's own number type for it.
fn table<T: Copy>(p: &Point, count: impl Fn(f64) -> T) -> Array2<T> {
    let counts = &p.inputs["table"];
    // The number of columns is a small whole number (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let columns = p.scalar("columns") as usize;
    let cells = counts.iter().map(|v| count(*v)).collect();
    Array2::from_shape_vec((counts.len() / columns, columns), cells).expect("a full table")
}

/// The test on whole counts, told whether the correction applies: only to 2 x 2 tables.
pub(crate) fn independence(
    p: &Point,
    test: impl Fn(&ArrayView2<'_, i64>, bool) -> StatsResult<(f64, f64)>,
) -> Outcome {
    // Whole numbers below 2^53 (the generator's grid).
    #[expect(clippy::cast_possible_truncation)]
    let counts = table(p, |v| v as i64);
    let correction = p.scalar("correction") > 0.5 && counts.dim() == (2, 2);
    statistic_and_pvalue(test(&counts.view(), correction))
}

/// The points of a dataset of tables that `chi2_yates` takes, 2 x 2 tables with the correction, or
/// all others.
pub(crate) fn tables(name: &str, yates: bool) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| {
        let square = p.inputs["table"].len() == 4 && p.scalar("columns") < 2.5;
        yates == (square && p.scalar("correction") > 0.5)
    });
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the {} points {} 2 x 2 tables with the correction. The full grid: {}",
        data.points.len(),
        if yates { "that are" } else { "but for" },
        data.header.grid
    );
    data
}

/// The test on the same table as floats, told whether to correct.
pub(crate) fn float_table(
    p: &Point,
    test: impl Fn(&ArrayView2<'_, f64>, bool) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let correction = p.scalar("correction") > 0.5;
    statistic_and_pvalue(test(&table(p, |v| v).view(), correction))
}

/// A two-sample t-test: the samples, whether their variances are equal, the alternative and what
/// to do with NaN.
type TwoSampleTest = fn(&Sample, &Sample, bool, Alternative, &str) -> StatsResult<TTestResult<f64>>;

/// The two-sample t-test on the point's patterns, each repeated `repeats` times.
pub(crate) fn two_samples(p: &Point, test: TwoSampleTest) -> Outcome {
    // A whole number up to 1e5 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let [x, y] = ["x", "y"].map(|k| Array1::from(p.inputs[k].repeat(p.scalar("repeats") as usize)));
    let equal_var = p.scalar("equal_var") > 0.5;
    match test(&x.view(), &y.view(), equal_var, side(p), "propagate") {
        Ok(r) => Outcome::Value([r.statistic, r.df, r.pvalue].map(|v| vec![v]).to_vec()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The one-sample t-test.
pub(crate) fn one_sample(
    p: &Point,
    test: fn(&Sample, f64, Alternative, &str) -> StatsResult<TTestResult<f64>>,
) -> Outcome {
    let x = ArrayView1::from(p.inputs["x"].as_slice());
    let r = test(&x, p.scalar("mu"), side(p), "propagate");
    statistic_and_pvalue(r.map(|r| (r.statistic, r.pvalue)))
}

/// The paired test of the sample against as many values `mu`.
pub(crate) fn paired(
    p: &Point,
    test: fn(&Sample, &Sample, Alternative, &str) -> StatsResult<TTestResult<f64>>,
) -> Outcome {
    let x = ArrayView1::from(p.inputs["x"].as_slice());
    let y = Array1::from_elem(x.len(), p.scalar("mu"));
    let r = test(&x, &y.view(), side(p), "propagate");
    statistic_and_pvalue(r.map(|r| (r.statistic, r.pvalue)))
}

/// Wilcoxon's two-sided test of the differences against zeros.
pub(crate) fn wilcoxon_test(
    p: &Point,
    test: impl Fn(&Sample, &Sample, &str, bool) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let d = Array1::from(p.inputs["d"].clone());
    let zero_method = if p.scalar("zero_method") > 0.5 {
        "pratt"
    } else {
        "wilcox"
    };
    let zeros = Array1::zeros(d.len());
    let correction = p.scalar("method") < 2.5;
    statistic_and_pvalue(test(&d.view(), &zeros.view(), zero_method, correction))
}

/// A test of two samples for an alternative, with or without the continuity correction.
type RankTest = fn(&Sample, &Sample, &str, bool) -> StatsResult<NonparametricTestResult<f64>>;

/// The signed-rank test of the differences against zeros.
pub(crate) fn signed_rank_test(p: &Point, test: RankTest) -> Outcome {
    let d = Array1::from(p.inputs["d"].clone());
    let zeros = Array1::zeros(d.len());
    let correction = p.scalar("method") < 2.5;
    let r = test(&d.view(), &zeros.view(), alternative(p), correction);
    statistic_and_pvalue(r.map(|r| (r.statistic, r.pvalue)))
}

/// The wilcoxon points that a function without an exact test covers, without the output `w_plus`:
/// both functions return min(W+, W-).
fn signed_rank_points(covers: &str, keep: impl Fn(&Point) -> bool) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "wilcoxon").unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("method") > 1.0 && keep(p));
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "w_plus");
    data.header.grid = format!(
        "the normal-approximation points (methods 2 and 3) {covers}, {} of them, without the \
         output w_plus: the function returns min(W+, W-). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The outcome of a t-test without its second output, the degrees of freedom.
pub(crate) fn without_df(outcome: Outcome) -> Outcome {
    match outcome {
        Outcome::Value(mut v) => {
            v.remove(1);
            Outcome::Value(v)
        }
        other => other,
    }
}

/// The points a Tukey test of at most `most_groups` groups of equal size n can have: df = k (n - 1).
pub(crate) fn tukey_points(most_groups: f64, most_df: f64) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "studentized_range_sf")
        .unwrap_or_else(|e| panic!("studentized_range_sf: {e}"));
    data.points.retain(|p| {
        let [k, df] = ["k", "df"].map(|name| p.scalar(name));
        k <= most_groups && df <= most_df && df % k == 0.0
    });
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points with k <= {most_groups} and df <= {most_df} a multiple of k, {} of them, each as the \
         p-value of the first two of k samples of df / k + 1 values: means 0 and q, the others q / 2, and \
         a mean square error that makes the standard error 1. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// What `tukey_hsd` at the 5% level gives for a pair: the two groups, the difference of their
/// means, the p-value and whether it is significant.
pub(crate) type TukeyPair = (usize, usize, f64, f64, bool);

/// Tukey's test of groups at a level.
type TukeyTest = fn(&[&ArrayView1<f64>], f64) -> StatsResult<Vec<TukeyPair>>;

/// One value of the first two groups of samples whose statistic is q.
pub(crate) fn tukey_pair(p: &Point, test: TukeyTest, value: impl Fn(&TukeyPair) -> f64) -> Outcome {
    let [k, df, q] = ["k", "df", "q"].map(|name| p.scalar(name));
    let n = df / k + 1.0;
    // Two values of the first group this far from its mean 0, and all others at the means of their
    // groups, so that q is exact: the mean square error is 2 spread^2 / df = n and the standard
    // error sqrt(n / n) = 1.
    let spread = (n * df / 2.0).sqrt();
    // Whole numbers up to 1001 (`tukey_points`).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (groups, size) = (k as usize, n as usize);
    let samples: Vec<Array1<f64>> = (0..groups)
        .map(|group| {
            let mean = [0.0, q].get(group).copied().unwrap_or(q / 2.0);
            let mut sample = Array1::from_elem(size, mean);
            if group == 0 {
                sample[0] = -spread;
                sample[1] = spread;
            }
            sample
        })
        .collect();
    let views: Vec<_> = samples.iter().map(|s| s.view()).collect();
    match test(&views.iter().collect::<Vec<_>>(), 0.05) {
        Ok(pairs) => Outcome::scalar(value(&pairs[0])),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The alternative in the t-tests' own type.
pub(crate) fn side(p: &Point) -> Alternative {
    match alternative(p) {
        "less" => Alternative::Less,
        "greater" => Alternative::Greater,
        _ => Alternative::TwoSided,
    }
}

pub(crate) fn goodness_of_fit(
    p: &Point,
    test: impl Fn(&ArrayView1<i64>, Option<ArrayView1<f64>>) -> StatsResult<ChiSquareResult<f64>>,
) -> Outcome {
    // Whole numbers up to 1e6 (the generator's grid).
    #[expect(clippy::cast_possible_truncation)]
    let observed: Array1<i64> = p.inputs["f_obs"].iter().map(|v| *v as i64).collect();
    let expected = ArrayView1::from(p.inputs["f_exp"].as_slice());
    let r = test(&observed.view(), Some(expected));
    statistic_and_pvalue(r.map(|r| (r.statistic, r.p_value)))
}

/// The chisquare points with ddof 0: the crate always takes k - 1 degrees of freedom.
pub(crate) fn without_ddof() -> Dataset {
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

/// The normal-approximation points of mannwhitneyu, without the statistic: the function has no
/// exact test and returns min(U1, U2), as documented.
pub(crate) fn normal_approximation() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "mannwhitneyu").unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("method") > 1.5);
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "statistic");
    data.header.grid = format!(
        "the normal-approximation points (methods 2 and 3), {} of them, without the output \
         statistic: the function returns min(U1, U2). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// Some `tukey_points` with the verdict at the 5% level in place of the p-value: 1 where it is below
/// 0.05, else 0.
pub(crate) fn tukey_verdicts(points: Dataset) -> Dataset {
    let mut data = points;
    for p in &mut data.points {
        for v in [&mut p.mpmath, &mut p.scipy] {
            let y = v.get_mut("y").expect("one output");
            y[0] = f64::from(u8::from(y[0] < 0.05));
        }
    }
    data.header.grid = format!(
        "whether the p-value is below 0.05, for {}",
        data.header.grid
    );
    data
}

/// The points of `wilcoxon` for a two-sided test.
pub(crate) fn two_sided_ranks() -> Dataset {
    signed_rank_points("of the two-sided test", |p| p.scalar("alternative") == 0.0)
}

/// The points of `wilcoxon` for a test that leaves zeros out.
pub(crate) fn ranks_without_zeros() -> Dataset {
    signed_rank_points("with zeros left out (zero_method 0)", |p| {
        p.scalar("zero_method") == 0.0
    })
}

/// The p-value of a Mann-Whitney test, told the alternative and whether to correct.
pub(crate) fn mann_whitney_test(
    p: &Point,
    test: impl Fn(&Sample, &Sample, &str, bool) -> StatsResult<f64>,
) -> Outcome {
    let [x, y] = samples(p);
    scalar(test(&x, &y, alternative(p), p.scalar("method") < 2.5))
}

/// F and its p-value for the point's groups.
pub(crate) fn analysis_of_variance(
    p: &Point,
    test: fn(&[&ArrayView1<f64>]) -> StatsResult<AnovaResult<f64>>,
) -> Outcome {
    let mut rest = p.inputs["x"].as_slice();
    let groups: Vec<_> = p.inputs["sizes"]
        .iter()
        .map(|size| {
            // Whole numbers up to 30 (the generator's grid).
            #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let (group, others) = rest.split_at(*size as usize);
            rest = others;
            ArrayView1::from(group)
        })
        .collect();
    let r = test(&groups.iter().collect::<Vec<_>>());
    statistic_and_pvalue(r.map(|r| (r.f_statistic, r.p_value)))
}
