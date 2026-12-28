//! How the points of the rank tests of several groups, the omnibus test of normality, the log-rank test, the G test of
//! conditional independence and the Hausman test reach scirs2-stats and `scirs2_stats_fix`.

use harness::{Dataset, Outcome, Point, workspace_root};
use scirs2_core::ndarray::{Array1, Array2, ArrayView1, ArrayView2};
use scirs2_stats::causal::conditional_independence::CITestResult;
use scirs2_stats::error::StatsResult;
use scirs2_stats::nonparametric::NonparametricTestResult;
use scirs2_stats::panel::{FEResult, HausmanTestResult, REResult};

/// The dataset with the points that `keep` lets pass; `which` says what they are.
fn some_points(name: &str, which: &str, keep: impl Fn(&Point) -> bool) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(keep);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the {} points {which}. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

pub(crate) fn pair(result: StatsResult<(f64, f64)>) -> Outcome {
    match result {
        Ok((statistic, p)) => Outcome::Value(vec![vec![statistic], vec![p]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

pub(crate) fn named(result: StatsResult<NonparametricTestResult<f64>>) -> StatsResult<(f64, f64)> {
    result.map(|r| (r.statistic, r.pvalue))
}

/// The groups of a point of `kruskal`.
pub(crate) fn groups(
    p: &Point,
    f: impl Fn(&[ArrayView1<f64>]) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let mut rest = p.inputs["x"].as_slice();
    let mut samples = Vec::new();
    for size in &p.inputs["sizes"] {
        // Whole numbers.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let (sample, others) = rest.split_at(*size as usize);
        samples.push(ArrayView1::from(sample));
        rest = others;
    }
    pair(f(&samples))
}

/// The table of a point of `friedmanchisquare`, a row for each subject.
pub(crate) fn subjects(
    p: &Point,
    f: impl Fn(&ArrayView2<f64>) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let x = &p.inputs["x"];
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k = p.scalar("k") as usize;
    let n = x.len() / k;
    let table = Array2::from_shape_fn((n, k), |(i, j)| x[j * n + i]);
    pair(f(&table.view()))
}

pub(crate) fn one_sample_test(
    p: &Point,
    f: impl Fn(&ArrayView1<f64>) -> StatsResult<(f64, f64)>,
) -> Outcome {
    pair(f(&ArrayView1::from(p.inputs["x"].as_slice())))
}

pub(crate) fn censored(
    p: &Point,
    f: impl Fn([&[f64]; 2], [&[bool]; 2]) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let [e1, e2] = ["e1", "e2"].map(|k| p.inputs[k].iter().map(|e| *e > 0.5).collect::<Vec<_>>());
    pair(f([&p.inputs["t1"], &p.inputs["t2"]], [&e1, &e2]))
}

/// The points of `ks_2samp` whose p-values are those for large samples: scirs2-stats has no exact ones.
pub(crate) fn large_sample_ks() -> Dataset {
    some_points("ks_2samp", "with the methods 0, 1 and 3", |p| {
        p.scalar("method") < 1.5 || p.scalar("method") > 2.5
    })
}

/// The two-sided ones of these points. The release's one-sided p-values are another approximation, without Hodges's
/// correction.
pub(crate) fn two_sided_ks() -> Dataset {
    some_points("ks_2samp", "with the method 3", |p| {
        p.scalar("method") > 2.5
    })
}

/// The Kolmogorov-Smirnov test of two samples. `[less, greater]` are the crate's names of the alternatives whose
/// distances are the largest F2 - F1 and the largest F1 - F2.
pub(crate) fn two_sample_ks(
    p: &Point,
    [less, greater]: [&str; 2],
    f: impl Fn(&ArrayView1<f64>, &ArrayView1<f64>, &str) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let [x, y] = ["x", "y"].map(|k| ArrayView1::from(p.inputs[k].as_slice()));
    let method = p.scalar("method");
    let alternative = if method < 0.5 {
        less
    } else if method < 1.5 {
        greater
    } else {
        "two-sided"
    };
    pair(f(&x, &y, alternative))
}

/// The tables without correction and without an empty row or column, of at most 100,000 counts.
pub(crate) fn observed_tables() -> Dataset {
    some_points(
        "chi2_contingency_g",
        "without the correction, with counts in every row and column and at most 100,000 of them",
        |p| {
            let cells = table(p);
            let lines = [cells.rows().into_iter(), cells.t().rows().into_iter()]
                .map(|mut lines| lines.all(|line| line.sum() > 0.0));
            p.scalar("correction") < 0.5 && lines == [true; 2] && cells.sum() <= 1e5
        },
    )
}

fn table(p: &Point) -> Array2<f64> {
    let cells = &p.inputs["table"];
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let columns = p.scalar("columns") as usize;
    Array2::from_shape_vec((cells.len() / columns, columns), cells.clone()).expect("a table")
}

/// The G test for the table of a point, as so many observations of its row and column.
pub(crate) fn observations(
    p: &Point,
    f: impl Fn(ArrayView2<f64>) -> StatsResult<CITestResult>,
) -> Outcome {
    let mut rows = Vec::new();
    for ((i, j), count) in table(p).indexed_iter() {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = *count as usize;
        #[allow(clippy::cast_precision_loss)]
        rows.extend([i as f64, j as f64].repeat(count));
    }
    let data = Array2::from_shape_vec((rows.len() / 2, 2), rows).expect("two columns");
    pair(f(data.view()).map(|r| (r.statistic, r.p_value)))
}

/// The points of `gamma_sf` that are chi-squared tails for at most 40 degrees of freedom, beyond at most 200: further
/// out the rounding of a standard error alone costs more digits than the tolerance leaves.
pub(crate) fn whole_degrees_of_freedom() -> Dataset {
    some_points(
        "gamma_sf",
        "with 0 < x <= 100 and a = 1/2, 1, 3/2, ... up to 20: the chi-squared tail for 2 a degrees of freedom beyond 2 x",
        |p| {
            let df = 2.0 * p.scalar("a");
            let x = p.scalar("x");
            df <= 40.0 && df.fract() == 0.0 && x > 0.0 && x <= 100.0
        },
    )
}

/// Two estimates of a panel model, each by its coefficients and standard errors; the Hausman test reads nothing else.
pub(crate) fn estimates(
    [fixed, fixed_errors]: [Array1<f64>; 2],
    [random, random_errors]: [Array1<f64>; 2],
) -> (FEResult<f64>, REResult<f64>) {
    let none = || Array1::zeros(0);
    let fixed = FEResult {
        coefficients: fixed,
        std_errors: fixed_errors,
        t_stats: none(),
        f_stat: 0.0,
        f_pvalue: 1.0,
        r2_within: 0.0,
        r2_between: 0.0,
        r2_overall: 0.0,
        n_obs: 0,
        n_entities: 0,
        residuals: none(),
        fitted: none(),
        entity_effects: None,
        time_effects: None,
    };
    let random = REResult {
        coefficients: random,
        std_errors: random_errors,
        t_stats: none(),
        sigma2_epsilon: 0.0,
        sigma2_u: 0.0,
        theta: 0.0,
        r2_overall: 0.0,
        fitted: none(),
        residuals: none(),
        blups: none(),
        n_obs: 0,
        n_entities: 0,
    };
    (fixed, random)
}

/// The p-value of the Hausman test whose statistic is twice the x of the point: the estimates differ in one of their 2 a
/// coefficients, by 1, with the standard error (2 x)^(-1/2).
pub(crate) fn hausman(
    p: &Point,
    f: impl Fn(&FEResult<f64>, &REResult<f64>) -> StatsResult<HausmanTestResult<f64>>,
) -> Outcome {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k = (2.0 * p.scalar("a")) as usize;
    let mut difference = Array1::zeros(k);
    difference[0] = 1.0;
    let error = (2.0 * p.scalar("x")).sqrt().recip();
    let (fixed, random) = estimates(
        [difference, Array1::from_elem(k, error)],
        [Array1::zeros(k), Array1::zeros(k)],
    );
    match f(&fixed, &random) {
        Ok(r) => Outcome::Value(vec![vec![r.p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}
