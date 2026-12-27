use std::cell::Cell;

use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::{Array1, Array2, ArrayView1};
use scirs2_stats::contingency::chi2_contingency;
use scirs2_stats::distributions::multivariate::normal::MultivariateNormal;
use scirs2_stats::distributions::{Beta, ChiSquare, Gamma, Normal, StudentT};
use scirs2_stats::error::StatsResult;
use scirs2_stats::kde::{KDE2D, Kernel, KernelDensityEstimate};
use scirs2_stats::spectral_density::{Window, periodogram};
use scirs2_stats::tests::anova::tukey_hsd;
use scirs2_stats::tests::ttest::{Alternative, ttest_1samp, ttest_ind};
use scirs2_stats::traits::{ContinuousCDF, ContinuousDistribution, Distribution};
use scirs2_stats::{
    BandwidthMethod, KDEConfig, KernelDensityEstimator, KernelType, ModeMethod, chi2_gof,
    chi2_independence, chi2_yates, iqr, iqr_simd, kendalltau, kernel_density_estimation, kurtosis,
    linregress, mann_whitney, mode, normalize_inplace, partial_corrr, pearsonr, point_biserialr,
    skew, spearmanr, wilcoxon, wilcoxon_signed_rank,
};

use crate::expected;

/// The dataset's window codes, in the order of its header
/// (`reference/rsv_reference/functions.py`, `_PSD_WINDOWS`): the crate's
/// windows are the symmetric ones (`2 pi t / (n - 1)`), as in the dataset,
/// and its Tukey window has alpha 0.5.
pub(crate) const WINDOWS: [Window; 6] = [
    Window::Rectangular,
    Window::Hann,
    Window::Hamming,
    Window::Blackman,
    Window::Bartlett,
    Window::Tukey,
];

/// `scipy.signal.periodogram(x, window=w, detrend, scaling='density')` on the
/// crate's `periodogram(x, window, detrend)`, which has fs = 1 and removes the
/// mean when `detrend` is true.
fn density(p: &Point) -> Outcome {
    // The window code is a small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let window = WINDOWS[p.scalar("window") as usize];
    let x = ArrayView1::from(p.inputs["x"].as_slice());
    match periodogram(&x, window, p.scalar("detrend") > 0.5) {
        Ok(r) => Outcome::Value(vec![r.frequencies.to_vec(), r.psd.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A density value, or the constructor's error.
pub(crate) fn scalar(r: StatsResult<f64>) -> Outcome {
    match r {
        Ok(v) => Outcome::scalar(v),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The statistic (a correlation coefficient, a rank sum) and p-value of a test, or its error.
pub(crate) fn statistic_and_pvalue(r: StatsResult<(f64, f64)>) -> Outcome {
    match r {
        Ok((c, pvalue)) => Outcome::Value(vec![vec![c], vec![pvalue]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

pub(crate) fn samples(p: &Point) -> [ArrayView1<'_, f64>; 2] {
    ["x", "y"].map(|k| ArrayView1::from(p.inputs[k].as_slice()))
}

/// The datasets' alternative code as the crate's name for it.
pub(crate) fn alternative(p: &Point) -> &'static str {
    match p.scalar("alternative") {
        a if a < 0.0 => "less",
        a if a > 0.0 => "greater",
        _ => "two-sided",
    }
}

type Sample<'a> = ArrayView1<'a, f64>;

/// The coefficient and p-value of a correlation test on the point's pairs, with its alternative.
pub(crate) fn correlation<'a>(
    p: &'a Point,
    test: impl Fn(&Sample<'a>, &Sample<'a>, &str) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let [x, y] = samples(p);
    let alternative = if p.inputs.contains_key("alternative") {
        alternative(p)
    } else {
        "two-sided"
    };
    statistic_and_pvalue(test(&x, &y, alternative))
}

/// The control variable of a partial correlation, as a matrix of one column.
pub(crate) fn control(p: &Point) -> Array2<f64> {
    let z = &p.inputs["z"];
    Array2::from_shape_vec((z.len(), 1), z.clone()).expect("a column")
}

/// The two-sided p-value alone.
pub(crate) fn correlation_pvalue<'a>(
    p: &'a Point,
    test: impl Fn(&Sample<'a>, &Sample<'a>, &str) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let [x, y] = samples(p);
    scalar(test(&x, &y, "two-sided").map(|(_, pvalue)| pvalue))
}

/// The point's variant of Kendall's tau.
pub(crate) fn variant(p: &Point) -> &'static str {
    if p.scalar("variant") > 0.5 { "c" } else { "b" }
}

/// Kendall's test on the pairs, repeated `repeats` times.
pub(crate) fn kendall_repeated(
    p: &Point,
    test: impl Fn(&Array1<f64>, &Array1<f64>, &str, &str) -> StatsResult<(f64, f64)>,
) -> Outcome {
    // A whole number up to 500 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let repeats = p.scalar("repeats") as usize;
    let [x, y] = ["x", "y"].map(|k| Array1::from(p.inputs[k].repeat(repeats)));
    statistic_and_pvalue(test(&x, &y, "b", "two-sided"))
}

/// Slope, intercept, r, p-value and standard error of a regression line.
pub(crate) fn regression<'a>(
    p: &'a Point,
    fit: impl Fn(&Sample<'a>, &Sample<'a>) -> StatsResult<(f64, f64, f64, f64, f64)>,
) -> Outcome {
    let [x, y] = samples(p);
    match fit(&x, &y) {
        Ok((slope, intercept, r, pvalue, stderr)) => Outcome::Value(
            [slope, intercept, r, pvalue, stderr]
                .map(|v| vec![v])
                .to_vec(),
        ),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The regression line's r and p-value.
pub(crate) fn regression_test<'a>(
    p: &'a Point,
    fit: impl Fn(&Sample<'a>, &Sample<'a>) -> StatsResult<(f64, f64, f64, f64, f64)>,
) -> Outcome {
    let [x, y] = samples(p);
    statistic_and_pvalue(fit(&x, &y).map(|(_, _, r, pvalue, _)| (r, pvalue)))
}

/// The dataset without `intercept_stderr`, which the crate does not return.
pub(crate) fn without_intercept_stderr() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "linregress").unwrap_or_else(|e| panic!("{e}"));
    data.header.outputs.retain(|o| o != "intercept_stderr");
    data.header.grid = format!(
        "all points, without the output intercept_stderr, which the crate does not return. {}",
        data.header.grid
    );
    data
}

/// The biased skewness on one thread.
fn skewness(p: &Point) -> Outcome {
    scalar(skew(
        &ArrayView1::from(p.inputs["x"].as_slice()),
        true,
        None,
    ))
}

/// The point's table of counts, as the crate's own number type for it.
fn table<T: Copy>(p: &Point, count: impl Fn(f64) -> T) -> Array2<T> {
    let counts = &p.inputs["table"];
    // The number of columns is a small whole number (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let columns = p.scalar("columns") as usize;
    let cells = counts.iter().map(|v| count(*v)).collect();
    Array2::from_shape_vec((counts.len() / columns, columns), cells).expect("a full table")
}

/// The test on whole counts: `chi2_yates` where the correction applies (2 x 2 tables), else
/// `chi2_independence`.
fn independence(p: &Point) -> Outcome {
    // Whole numbers below 2^53 (the generator's grid).
    #[expect(clippy::cast_possible_truncation)]
    let counts = table(p, |v| v as i64);
    let r = if p.scalar("correction") > 0.5 && counts.dim() == (2, 2) {
        chi2_yates::<f64, i64>(&counts.view())
    } else {
        chi2_independence::<f64, i64>(&counts.view())
    };
    statistic_and_pvalue(r.map(|r| (r.statistic, r.p_value)))
}

fn float_table(p: &Point) -> Outcome {
    let r = chi2_contingency(&table(p, |v| v).view(), p.scalar("correction") > 0.5, None);
    statistic_and_pvalue(r.map(|(statistic, pvalue, _, _)| (statistic, pvalue)))
}

/// The two-sample t-test on the point's patterns, each repeated `repeats` times.
fn two_samples(p: &Point) -> Outcome {
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let [x, y] = ["x", "y"].map(|k| Array1::from(p.inputs[k].repeat(p.scalar("repeats") as usize)));
    let equal_var = p.scalar("equal_var") > 0.5;
    match ttest_ind(&x.view(), &y.view(), equal_var, side(p), "propagate") {
        Ok(r) => Outcome::Value([r.statistic, r.df, r.pvalue].map(|v| vec![v]).to_vec()),
        Err(e) => Outcome::Error(e.to_string()),
    }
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
fn without_df(outcome: Outcome) -> Outcome {
    match outcome {
        Outcome::Value(mut v) => {
            v.remove(1);
            Outcome::Value(v)
        }
        other => other,
    }
}

/// The points a Tukey test of 2 to 6 groups of equal size n can have: df = k (n - 1). More
/// groups are an error, as `tukey_hsd` documents.
fn tukey_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "studentized_range_sf")
        .unwrap_or_else(|e| panic!("studentized_range_sf: {e}"));
    data.points.retain(|p| {
        let [k, df] = ["k", "df"].map(|name| p.scalar(name));
        k <= 6.0 && df <= 1000.0 && df % k == 0.0
    });
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points with k <= 6 and df <= 1000 a multiple of k, {} of them, each as the p-value \
         of the first two of k samples of df / k + 1 values: means 0 and q, the others q / 2, and \
         a mean square error that makes the standard error 1. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// What `tukey_hsd` at the 5% level gives for a pair: the two groups, the difference of their
/// means, the p-value and whether it is significant.
type TukeyPair = (usize, usize, f64, f64, bool);

/// One value of the first two groups of samples whose statistic is q.
fn tukey_pair(p: &Point, value: impl Fn(&TukeyPair) -> f64) -> Outcome {
    let [k, df, q] = ["k", "df", "q"].map(|name| p.scalar(name));
    let n = df / k + 1.0;
    // Two values this far from the mean and n - 2 at it: the sum of squares is n (n - 1), so
    // the mean square error is n and the standard error sqrt(n / n) = 1.
    let spread = (n * (n - 1.0) / 2.0).sqrt();
    // Whole numbers up to 1001 (`tukey_points`).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (groups, size) = (k as usize, n as usize);
    let samples: Vec<Array1<f64>> = (0..groups)
        .map(|group| {
            let mean = [0.0, q].get(group).copied().unwrap_or(q / 2.0);
            let mut sample = Array1::from_elem(size, mean);
            sample[0] -= spread;
            sample[1] += spread;
            sample
        })
        .collect();
    let views: Vec<_> = samples.iter().map(|s| s.view()).collect();
    match tukey_hsd(&views.iter().collect::<Vec<_>>(), 0.05) {
        Ok(pairs) => Outcome::scalar(value(&pairs[0])),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The name of the point's interpolation method, by the datasets' code for it.
fn quartile_method(p: &Point) -> &'static str {
    // A small whole number (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let code = p.scalar("method") as usize;
    ["linear", "lower", "higher", "midpoint", "nearest"][code]
}

fn quartile_range(p: &Point) -> Outcome {
    let x = ArrayView1::from(p.inputs["x"].as_slice());
    scalar(iqr(&x, Some(quartile_method(p))))
}

/// The variant that selects the quartiles without sorting. Its second and last arguments (outlier
/// bounds, kept dimensions) are unused.
fn quartile_range_simd(p: &Point) -> Outcome {
    let mut x = Array1::from(p.inputs["x"].clone());
    scalar(iqr_simd(&mut x.view_mut(), 1.5, quartile_method(p), false))
}

/// The most frequent value and its count, on whole numbers.
fn most_frequent(p: &Point) -> Outcome {
    // Whole numbers up to 2^53 (the generator's grid).
    #[expect(clippy::cast_possible_truncation)]
    let x: Array1<i64> = p.inputs["x"].iter().map(|v| *v as i64).collect();
    match mode(&x.view(), ModeMethod::Unimodal) {
        #[expect(clippy::cast_precision_loss)]
        Ok(m) => Outcome::Value(vec![vec![m.values[0] as f64], vec![m.counts[0] as f64]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The first or second raw moment from the distribution's mean and variance.
fn raw_moment(p: &Point, d: StatsResult<impl Distribution<f64>>) -> Outcome {
    scalar(d.map(|d| {
        if p.scalar("order") < 1.5 {
            d.mean()
        } else {
            d.mean() * d.mean() + d.var()
        }
    }))
}

/// The points of orders 1 and 2: the crate's distributions have no skewness.
fn two_moments(dataset: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), dataset).unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(|p| p.scalar("order") < 2.5);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of order 1 and 2, {} of them: the crate's distributions have a mean and a \
         variance but no skewness. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The central interval from the two quantiles.
fn normal_interval(p: &Point) -> Outcome {
    let c = p.scalar("confidence");
    let limits = Normal::new(p.scalar("loc"), p.scalar("scale"))
        .and_then(|d| Ok((d.ppf((1.0 - c) / 2.0)?, d.ppf((1.0 + c) / 2.0)?)));
    statistic_and_pvalue(limits)
}

/// The log-density of `repeats` independent copies of the point's block.
fn mvn_logpdf(p: &Point) -> Outcome {
    // At most 400 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let repeats = p.scalar("repeats") as usize;
    let block = p.inputs["x"].len();
    let dim = block * repeats;
    let cov = Array2::from_shape_fn((dim, dim), |(i, j)| {
        if i / block == j / block {
            p.inputs["cov"][i % block * block + j % block]
        } else {
            0.0
        }
    });
    let [x, mean] = ["x", "mean"].map(|k| Array1::from(p.inputs[k].repeat(repeats)));
    scalar(MultivariateNormal::new(mean, cov).map(|d| d.logpdf(&x)))
}

/// The alternative in the t-tests' own type.
fn side(p: &Point) -> Alternative {
    match alternative(p) {
        "less" => Alternative::Less,
        "greater" => Alternative::Greater,
        _ => Alternative::TwoSided,
    }
}

/// The point's sample, repeated `repeats` times.
fn repeated(p: &Point) -> Vec<f64> {
    // A whole number up to 1e4 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    p.inputs["x"].repeat(p.scalar("repeats") as usize)
}

/// One coordinate per row, the shape the multivariate estimator takes.
fn column(x: Vec<f64>) -> Array2<f64> {
    Array2::from_shape_vec((x.len(), 1), x).expect("one column")
}

fn densities(r: StatsResult<Array1<f64>>) -> Outcome {
    match r {
        Ok(d) => Outcome::Value(vec![d.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn density_1d(p: &Point) -> Outcome {
    let kde = KernelDensityEstimate::with_bandwidth(&repeated(p), p.scalar("h"), Kernel::Gaussian);
    Outcome::Value(vec![kde.evaluate_batch(&p.inputs["xq"])])
}

/// The estimator for any number of dimensions, told to use the bandwidth it is given.
fn fixed_bandwidth(data: &Array2<f64>, h: f64, places: &Array2<f64>) -> Outcome {
    let config = KDEConfig {
        bandwidth_method: BandwidthMethod::Fixed,
        ..KDEConfig::default()
    };
    let mut kde = KernelDensityEstimator::new(KernelType::Gaussian, h, config);
    densities(
        kde.fit(&data.view())
            .and_then(|()| kde.score_samples(&places.view())),
    )
}

fn estimator_1d(p: &Point) -> Outcome {
    let places = column(p.inputs["xq"].clone());
    fixed_bandwidth(&column(repeated(p)), p.scalar("h"), &places)
}

fn one_call_1d(p: &Point) -> Outcome {
    let (data, places) = (column(repeated(p)), column(p.inputs["xq"].clone()));
    densities(kernel_density_estimation(
        &data.view(),
        &places.view(),
        Some(KernelType::Gaussian),
        Some(p.scalar("h")),
    ))
}

fn density_2d(p: &Point) -> Outcome {
    let [x, y, xq, yq] = ["x", "y", "xq", "yq"].map(|k| &p.inputs[k]);
    match KDE2D::with_bandwidths(x, y, p.scalar("hx"), p.scalar("hy"), Kernel::Gaussian) {
        Ok(kde) => Outcome::Value(vec![
            xq.iter()
                .zip(yq)
                .map(|(a, b)| kde.evaluate(*a, *b))
                .collect(),
        ]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The two-dimensional points with one bandwidth, all that the estimator for any number of
/// dimensions takes.
fn round_kernels() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "gaussian_kde_2d").unwrap_or_else(|e| panic!("{e}"));
    data.points
        .retain(|p| p.scalar("hx").to_bits() == p.scalar("hy").to_bits());
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points with hx = hy, {} of them: the crate takes one bandwidth for all \
         directions. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

fn estimator_2d(p: &Point) -> Outcome {
    let [data, places] = [["x", "y"], ["xq", "yq"]].map(|k| {
        let [a, b] = k.map(|k| &p.inputs[k]);
        Array2::from_shape_fn((a.len(), 2), |(i, j)| if j == 0 { a[i] } else { b[i] })
    });
    fixed_bandwidth(&data, p.scalar("hx"), &places)
}

/// Pearson's kurtosis with the biased moments, on one thread.
fn pearson_kurtosis(p: &Point) -> Outcome {
    let x = ArrayView1::from(p.inputs["x"].as_slice());
    scalar(kurtosis(&x, false, true, None))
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

fn goodness_of_fit(p: &Point) -> Outcome {
    // Whole numbers up to 1e6 (the generator's grid).
    #[expect(clippy::cast_possible_truncation)]
    let observed: Array1<i64> = p.inputs["f_obs"].iter().map(|v| *v as i64).collect();
    let expected = ArrayView1::from(p.inputs["f_exp"].as_slice());
    let r = chi2_gof(&observed.view(), Some(expected));
    statistic_and_pvalue(r.map(|r| (r.statistic, r.p_value)))
}

/// The normal-approximation points of mannwhitneyu, without the statistic: the function has no
/// exact test and returns min(U1, U2), as documented.
fn normal_approximation() -> Dataset {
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

/// `tukey_points` with the verdict at the 5% level in place of the p-value: 1 where it is below
/// 0.05, else 0.
fn tukey_verdicts() -> Dataset {
    let mut data = tukey_points();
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

/// The standard scores of `x` repeated `repeats` times with the population
/// standard deviation (ddof 0): those of the first period, as in the dataset.
fn standard_scores(p: &Point) -> Outcome {
    let x = &p.inputs["x"];
    // A whole number of at most 1e5 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let mut z = Array1::from(x.repeat(p.scalar("repeats") as usize));
    match normalize_inplace(&mut z.view_mut(), 0) {
        Ok(()) => Outcome::Value(vec![z.iter().take(x.len()).copied().collect()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A distribution of the user's own, which gives the crate its cdf alone, as
/// `scipy.stats.rv_continuous` with `_cdf`; `ppf` is the trait's default. Counts the
/// calls of the cdf: the default doubles its bracket until the cdf passes p, with no
/// limit, so an endless search ends in a panic, which counts as a wrong answer.
struct User(integrands::UserDistribution, Cell<u32>);

/// Far above what the search can use: a bracket reaches infinity after 1,021
/// doublings, and 100 halvings follow.
const MOST_CALLS: u32 = 10_000;

impl Distribution<f64> for User {
    fn mean(&self) -> f64 {
        f64::NAN
    }

    fn var(&self) -> f64 {
        f64::NAN
    }

    fn std(&self) -> f64 {
        f64::NAN
    }

    fn rvs(&self, _size: usize) -> StatsResult<Array1<f64>> {
        Ok(Array1::from_vec(Vec::new()))
    }

    fn entropy(&self) -> f64 {
        f64::NAN
    }
}

impl ContinuousDistribution<f64> for User {
    fn pdf(&self, _x: f64) -> f64 {
        f64::NAN
    }

    fn cdf(&self, x: f64) -> f64 {
        self.1.set(self.1.get() + 1);
        assert!(self.1.get() <= MOST_CALLS, "the search does not end");
        self.0.cdf(x)
    }
}

/// `scipy.stats.rv_continuous.ppf(p, scale=scale)`.
fn user_quantile(p: &Point) -> Outcome {
    let d = integrands::UserDistribution::new(p.scalar("kind"), p.scalar("scale"));
    let d = User(d, Cell::new(0));
    scalar(d.ppf(p.scalar("p")))
}

#[test]
fn scirs2_stats_matches_reference() {
    let results = [
        Check {
            function: "scirs2_stats::spectral_density::periodogram",
            dataset: "periodogram",
            expected: &[Expected {
                finding: "128-scirs2-stats-periodogram-odd-length",
                points: expected::PERIODOGRAM,
            }],
        }
        .run(density),
        Check {
            function: "scirs2_stats::distributions::Normal::pdf",
            dataset: "norm_pdf",
            expected: &[],
        }
        .run(|p| scalar(Normal::new(0.0, 1.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::StudentT::pdf",
            dataset: "t_pdf",
            expected: &[Expected {
                finding: "165-scirs2-stats-student-t-pdf",
                points: expected::T_PDF,
            }],
        }
        .run(|p| scalar(StudentT::new(p.scalar("df"), 0.0, 1.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[Expected {
                finding: "168-scirs2-stats-gamma-pdf-subnormal",
                points: expected::GAMMA_PDF,
            }],
        }
        .run(|p| scalar(Gamma::new(p.scalar("a"), 1.0, 0.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::ChiSquare::pdf",
            dataset: "chi2_pdf",
            expected: &[Expected {
                finding: "166-scirs2-stats-chi-square-pdf",
                points: expected::CHI2_PDF,
            }],
        }
        .run(|p| scalar(ChiSquare::new(p.scalar("df"), 0.0, 1.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[Expected {
                finding: "167-scirs2-stats-beta-pdf",
                points: expected::BETA_PDF,
            }],
        }
        .run(|p| {
            let d = Beta::new(p.scalar("a"), p.scalar("b"), 0.0, 1.0);
            scalar(d.map(|d| d.pdf(p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::distributions::Gamma::isf",
            dataset: "gamma_isf",
            expected: &[Expected {
                finding: "202-scirs2-special-gammainccinv-subnormal",
                points: expected::GAMMA_ISF,
            }],
        }
        .run(|p| scalar(Gamma::new(p.scalar("a"), 1.0, 0.0).and_then(|d| d.isf(p.scalar("q"))))),
        Check {
            function: "scirs2_stats::distributions::ChiSquare, ContinuousCDF::isf",
            dataset: "chi2_isf",
            expected: &[Expected {
                finding: "200-scirs2-stats-chi-square-isf",
                points: expected::CHI2_ISF,
            }],
        }
        .run(|p| {
            scalar(ChiSquare::new(p.scalar("df"), 0.0, 1.0).and_then(|d| d.isf(p.scalar("q"))))
        }),
        Check {
            function: "scirs2_stats::distributions::Beta, ContinuousCDF::isf",
            dataset: "beta_isf",
            expected: &[Expected {
                finding: "201-scirs2-stats-beta-isf",
                points: expected::BETA_ISF,
            }],
        }
        .run(|p| {
            let d = Beta::new(p.scalar("a"), p.scalar("b"), 0.0, 1.0);
            scalar(d.and_then(|d| d.isf(p.scalar("q"))))
        }),
        Check {
            function: "scirs2_stats::distributions::StudentT::cdf",
            dataset: "t_cdf",
            expected: &[Expected {
                finding: "302-scirs2-stats-student-t-cdf",
                points: expected::T_CDF,
            }],
        }
        .run(|p| {
            let d = StudentT::new(p.scalar("df"), 0.0, 1.0);
            scalar(d.map(|d| d.cdf(p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::distributions::StudentT::sf",
            dataset: "t_sf",
            expected: &[Expected {
                finding: "302-scirs2-stats-student-t-cdf",
                points: expected::T_SF,
            }],
        }
        .run(|p| {
            let d = StudentT::new(p.scalar("df"), 0.0, 1.0);
            scalar(d.map(|d| d.sf(p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::pearsonr",
            dataset: "pearsonr",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::PEARSON_SIDE,
                },
                Expected {
                    finding: "173-scirs2-stats-correlation-p-value-near-one",
                    points: expected::PEARSON_LINE,
                },
                Expected {
                    finding: "174-scirs2-stats-pearsonr-scale",
                    points: expected::PEARSON_SCALE,
                },
            ],
        }
        .run(|p| correlation(p, pearsonr)),
        Check {
            function: "scirs2_stats::pearsonr",
            dataset: "pearsonr_near",
            expected: &[Expected {
                finding: "173-scirs2-stats-correlation-p-value-near-one",
                points: expected::PEARSON_NEAR,
            }],
        }
        .run(|p| correlation_pvalue(p, pearsonr)),
        Check {
            function: "scirs2_stats::pearsonr",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "303-scirs2-stats-correlation-offset",
                points: expected::PEARSON_OFFSET,
            }],
        }
        .run(|p| correlation(p, pearsonr)),
        Check {
            function: "scirs2_stats::point_biserialr",
            dataset: "pointbiserialr",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::BISERIAL_SIDE,
                },
                Expected {
                    finding: "174-scirs2-stats-pearsonr-scale",
                    points: expected::BISERIAL_SCALE,
                },
                Expected {
                    finding: "302-scirs2-stats-student-t-cdf",
                    points: expected::BISERIAL_TAIL,
                },
            ],
        }
        .run(|p| correlation(p, point_biserialr)),
        Check {
            function: "scirs2_stats::partial_corrr",
            dataset: "partial_corr",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::PARTIAL_SIDE,
                },
                Expected {
                    finding: "174-scirs2-stats-pearsonr-scale",
                    points: expected::PARTIAL_SCALE,
                },
                Expected {
                    finding: "304-scirs2-stats-partial-correlation-control",
                    points: expected::PARTIAL_CONTROL,
                },
            ],
        }
        .run(|p| {
            let control = control(p);
            correlation(p, |x, y, side| partial_corrr(x, y, &control, side))
        }),
        Check {
            function: "scirs2_stats::linregress (r and p-value)",
            dataset: "pearsonr_offset",
            expected: &[Expected {
                finding: "303-scirs2-stats-correlation-offset",
                points: expected::PEARSON_OFFSET,
            }],
        }
        .run(|p| regression_test(p, linregress)),
        Check {
            function: "scirs2_stats::spearmanr",
            dataset: "spearmanr",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::SPEARMAN_SIDE,
                },
                Expected {
                    finding: "173-scirs2-stats-correlation-p-value-near-one",
                    points: expected::SPEARMAN_SWAPPED,
                },
            ],
        }
        .run(|p| correlation(p, spearmanr)),
        Check {
            function: "scirs2_stats::kendalltau",
            dataset: "kendalltau",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::KENDALL_SIDE,
                },
                Expected {
                    finding: "172-scirs2-stats-kendalltau-ties",
                    points: expected::KENDALL_TIES,
                },
            ],
        }
        .run(|p| correlation(p, |x, y, side| kendalltau(x, y, variant(p), side))),
        Check {
            function: "scirs2_stats::kendalltau",
            dataset: "kendalltau_long",
            expected: &[Expected {
                finding: "172-scirs2-stats-kendalltau-ties",
                points: expected::KENDALL_LONG,
            }],
        }
        .run(|p| kendall_repeated(p, kendalltau)),
        Check {
            function: "scirs2_stats::linregress",
            dataset: "linregress",
            expected: &[
                Expected {
                    finding: "177-scirs2-stats-linregress-size",
                    points: expected::LINREGRESS_SIZE,
                },
                Expected {
                    finding: "178-scirs2-stats-linregress-near-line",
                    points: expected::LINREGRESS_LINE,
                },
            ],
        }
        .run_on(without_intercept_stderr(), |p| regression(p, linregress)),
        Check {
            function: "scirs2_stats::skew",
            dataset: "skew",
            expected: &[
                Expected {
                    finding: "179-scirs2-stats-skew",
                    points: expected::SKEW_SIZE,
                },
                Expected {
                    finding: "179-scirs2-stats-skew",
                    points: expected::SKEW_CONSTANT,
                },
            ],
        }
        .run(skewness),
        Check {
            function: "scirs2_stats::skew",
            dataset: "skew_offset",
            expected: &[Expected {
                finding: "179-scirs2-stats-skew",
                points: expected::SKEW_OFFSET,
            }],
        }
        .run(skewness),
        Check {
            function: "scirs2_stats::chi2_independence, chi2_yates",
            dataset: "chi2_contingency",
            expected: &[Expected {
                finding: "187-scirs2-stats-chi-square-cdf",
                points: expected::CONTINGENCY_TAIL,
            }],
        }
        .run(independence),
        Check {
            function: "scirs2_stats::chi2_independence, chi2_yates",
            dataset: "chi2_contingency_near",
            expected: &[Expected {
                finding: "192-scirs2-stats-chi2-near-independence",
                points: expected::CONTINGENCY_NEAR,
            }],
        }
        .run(independence),
        Check {
            function: "scirs2_stats::contingency::chi2_contingency",
            dataset: "chi2_contingency",
            expected: &[
                Expected {
                    finding: "187-scirs2-stats-chi-square-cdf",
                    points: expected::CONTINGENCY_TAIL,
                },
                Expected {
                    finding: "190-scirs2-stats-undefined-tests",
                    points: expected::CONTINGENCY_EMPTY,
                },
            ],
        }
        .run(float_table),
        Check {
            function: "scirs2_stats::contingency::chi2_contingency",
            dataset: "chi2_contingency_near",
            expected: &[Expected {
                finding: "192-scirs2-stats-chi2-near-independence",
                points: expected::CONTINGENCY_NEAR,
            }],
        }
        .run(float_table),
        Check {
            function: "scirs2_stats::ttest_ind",
            dataset: "ttest_ind",
            expected: &[
                Expected {
                    finding: "188-scirs2-stats-ttest-tail",
                    points: expected::TTEST_TAIL,
                },
                Expected {
                    finding: "189-scirs2-stats-ttest-size",
                    points: expected::TTEST_SIZE,
                },
            ],
        }
        .run(two_samples),
        Check {
            function: "scirs2_stats::ttest_ind",
            dataset: "ttest_ind_offset",
            expected: &[Expected {
                finding: "191-scirs2-stats-ttest-offset",
                points: expected::TTEST_OFFSET,
            }],
        }
        .run(two_samples),
        Check {
            function: "scirs2_stats::ttest_ind",
            dataset: "ttest_ind_constant",
            expected: &[Expected {
                finding: "190-scirs2-stats-undefined-tests",
                points: expected::TTEST_CONSTANT,
            }],
        }
        .run(|p| without_df(two_samples(p))),
        Check {
            function: "scirs2_stats::wilcoxon",
            dataset: "wilcoxon",
            expected: &[
                Expected {
                    finding: "193-scirs2-stats-wilcoxon-ties",
                    points: expected::WILCOXON_TIES,
                },
                Expected {
                    finding: "194-scirs2-stats-wilcoxon-continuity",
                    points: expected::WILCOXON_CENTRE,
                },
            ],
        }
        .run_on(
            signed_rank_points("of the two-sided test", |p| p.scalar("alternative") == 0.0),
            |p| {
                let d = Array1::from(p.inputs["d"].clone());
                let zeros = Array1::zeros(d.len());
                let zero_method = if p.scalar("zero_method") > 0.5 {
                    "pratt"
                } else {
                    "wilcox"
                };
                statistic_and_pvalue(wilcoxon(
                    &d.view(),
                    &zeros.view(),
                    zero_method,
                    (1.5..2.5).contains(&p.scalar("method")),
                ))
            },
        ),
        Check {
            function: "scirs2_stats::wilcoxon_signed_rank",
            dataset: "wilcoxon",
            expected: &[
                Expected {
                    finding: "194-scirs2-stats-wilcoxon-continuity",
                    points: expected::WILCOXON_CENTRE,
                },
                Expected {
                    finding: "194-scirs2-stats-wilcoxon-continuity",
                    points: expected::SIGNED_RANK_CORRECTION,
                },
                Expected {
                    finding: "195-scirs2-stats-wilcoxon-small-differences",
                    points: expected::SIGNED_RANK_SIZE,
                },
            ],
        }
        .run_on(
            signed_rank_points("with zeros left out (zero_method 0)", |p| {
                p.scalar("zero_method") == 0.0
            }),
            |p| {
                let d = Array1::from(p.inputs["d"].clone());
                let zeros = Array1::zeros(d.len());
                let correction = (1.5..2.5).contains(&p.scalar("method"));
                let r = wilcoxon_signed_rank(&d.view(), &zeros.view(), alternative(p), correction);
                statistic_and_pvalue(r.map(|r| (r.statistic, r.pvalue)))
            },
        ),
        Check {
            function: "scirs2_stats::tests::anova::tukey_hsd (p-value)",
            dataset: "studentized_range_sf",
            expected: &[Expected {
                finding: "205-scirs2-stats-tukey-hsd",
                points: expected::TUKEY_HSD,
            }],
        }
        .run_on(tukey_points(), |p| tukey_pair(p, |pair| pair.3)),
        Check {
            function: "scirs2_stats::iqr",
            dataset: "iqr",
            expected: &[
                Expected {
                    finding: "121-scirs2-stats-iqr-nearest",
                    points: expected::IQR_NEAREST,
                },
                Expected {
                    finding: "208-scirs2-stats-iqr-midpoint",
                    points: expected::IQR_MIDPOINT,
                },
            ],
        }
        .run(quartile_range),
        Check {
            function: "scirs2_stats::iqr",
            dataset: "iqr_offset",
            expected: &[
                Expected {
                    finding: "207-scirs2-stats-iqr-offset",
                    points: expected::IQR_OFFSET,
                },
                Expected {
                    finding: "207-scirs2-stats-iqr-offset",
                    points: expected::IQR_OFFSET_TEN,
                },
            ],
        }
        .run(quartile_range),
        Check {
            function: "scirs2_stats::iqr_simd",
            dataset: "iqr",
            expected: &[
                Expected {
                    finding: "206-scirs2-stats-iqr-simd",
                    points: expected::IQR_SIMD,
                },
                Expected {
                    finding: "121-scirs2-stats-iqr-nearest",
                    points: expected::IQR_NEAREST,
                },
                Expected {
                    finding: "208-scirs2-stats-iqr-midpoint",
                    points: expected::IQR_MIDPOINT,
                },
            ],
        }
        .run(quartile_range_simd),
        Check {
            function: "scirs2_stats::iqr_simd",
            dataset: "iqr_offset",
            expected: &[
                Expected {
                    finding: "206-scirs2-stats-iqr-simd",
                    points: expected::IQR_SIMD_OFFSET,
                },
                Expected {
                    finding: "207-scirs2-stats-iqr-offset",
                    points: expected::IQR_OFFSET,
                },
            ],
        }
        .run(quartile_range_simd),
        Check {
            function: "scirs2_stats::mode (Unimodal)",
            dataset: "mode",
            expected: &[],
        }
        .run(most_frequent),
        Check {
            function: "scirs2_stats::distributions::Normal, mean and var",
            dataset: "norm_moment",
            expected: &[],
        }
        .run_on(two_moments("norm_moment"), |p| {
            raw_moment(p, Normal::new(p.scalar("loc"), p.scalar("scale")))
        }),
        Check {
            function: "scirs2_stats::distributions::StudentT, mean and var",
            dataset: "t_moment",
            expected: &[Expected {
                finding: "210-scirs2-stats-student-t-variance",
                points: expected::T_VARIANCE,
            }],
        }
        .run_on(two_moments("t_moment"), |p| {
            raw_moment(
                p,
                StudentT::new(p.scalar("df"), p.scalar("loc"), p.scalar("scale")),
            )
        }),
        Check {
            function: "scirs2_stats::distributions::Normal::ppf (interval)",
            dataset: "norm_interval",
            expected: &[],
        }
        .run(normal_interval),
        Check {
            function: "scirs2_stats::distributions::multivariate::MultivariateNormal::logpdf",
            dataset: "multivariate_normal_logpdf",
            expected: &[Expected {
                finding: "209-scirs2-stats-multivariate-normal",
                points: expected::MVN_LOGPDF,
            }],
        }
        .run(mvn_logpdf),
        Check {
            function: "scirs2_stats::distributions::multivariate::MultivariateNormal::logpdf",
            dataset: "multivariate_normal_logpdf_near",
            expected: &[],
        }
        .run(mvn_logpdf),
        Check {
            function: "scirs2_stats::distributions::Normal::cdf",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(|p| scalar(Normal::new(0.0, 1.0).map(|d| d.cdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::Normal, ContinuousCDF::sf",
            dataset: "norm_sf",
            expected: &[],
        }
        .run(|p| scalar(Normal::new(0.0, 1.0).map(|d| d.sf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::Normal::ppf",
            dataset: "norm_ppf",
            expected: &[],
        }
        .run(|p| scalar(Normal::new(0.0, 1.0).and_then(|d| d.ppf(p.scalar("p"))))),
        Check {
            function: "scirs2_stats::distributions::Normal, ContinuousCDF::isf",
            dataset: "norm_isf",
            expected: &[],
        }
        .run(|p| scalar(Normal::new(0.0, 1.0).and_then(|d| d.isf(p.scalar("q"))))),
        Check {
            function: "scirs2_stats::distributions::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| scalar(Gamma::new(p.scalar("a"), 1.0, 0.0).map(|d| d.cdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::Gamma::ppf",
            dataset: "gamma_ppf",
            expected: &[Expected { finding: "202-scirs2-special-gammainccinv-subnormal", points: expected::GAMMA_PPF, },],
        }
        .run(|p| scalar(Gamma::new(p.scalar("a"), 1.0, 0.0).and_then(|d| d.ppf(p.scalar("p"))))),
        Check {
            function: "scirs2_stats::distributions::ChiSquare, ContinuousDistribution::ppf (half of it, at df = 2a)",
            dataset: "gamma_ppf",
            expected: &[Expected { finding: "200-scirs2-stats-chi-square-isf", points: expected::CHI2_PPF, },],
        }
        .run(|p| {
            let d = ChiSquare::new(2.0 * p.scalar("a"), 0.0, 1.0);
            scalar(d.and_then(|d| Ok(ContinuousDistribution::ppf(&d, p.scalar("p"))? / 2.0)))
        }),
        Check {
            function: "scirs2_stats::ttest_1samp",
            dataset: "ttest_1samp",
            expected: &[Expected { finding: "188-scirs2-stats-ttest-tail", points: expected::TTEST_1SAMP, },],
        }
        .run(|p| {
            let x = ArrayView1::from(p.inputs["x"].as_slice());
            let r = ttest_1samp(&x, p.scalar("mu"), side(p), "propagate");
            statistic_and_pvalue(r.map(|r| (r.statistic, r.pvalue)))
        }),
        Check {
            function: "scirs2_stats::chi2_gof",
            dataset: "chisquare",
            expected: &[Expected { finding: "187-scirs2-stats-chi-square-cdf", points: expected::CHI2_GOF, },],
        }
        .run_on(without_ddof(), goodness_of_fit),
        Check {
            function: "scirs2_stats::mann_whitney (p-value)",
            dataset: "mannwhitneyu",
            expected: &[Expected { finding: "221-scirs2-stats-mann-whitney", points: expected::MANN_WHITNEY_TIES, }, Expected { finding: "221-scirs2-stats-mann-whitney", points: expected::MANN_WHITNEY_SIDE, }, Expected { finding: "221-scirs2-stats-mann-whitney", points: expected::MANN_WHITNEY_CONTINUITY, },],
        }
        .run_on(normal_approximation(), |p| {
            let [x, y] = samples(p);
            let correction = p.scalar("method") < 2.5;
            scalar(mann_whitney(&x, &y, alternative(p), correction).map(|(_, pvalue)| pvalue))
        }),
        Check {
            function: "scirs2_stats::kurtosis (fisher false, bias true)",
            dataset: "kurtosis",
            expected: &[Expected { finding: "222-scirs2-stats-kurtosis", points: expected::KURTOSIS_FIVE, }, Expected { finding: "222-scirs2-stats-kurtosis", points: expected::KURTOSIS_CONSTANT, }, Expected { finding: "222-scirs2-stats-kurtosis", points: expected::KURTOSIS_SIZE, },],
        }
        .run(pearson_kurtosis),
        Check {
            function: "scirs2_stats::kurtosis (fisher false, bias true)",
            dataset: "kurtosis_offset",
            expected: &[Expected { finding: "222-scirs2-stats-kurtosis", points: expected::KURTOSIS_FIVE_OFFSET, }, Expected { finding: "222-scirs2-stats-kurtosis", points: expected::KURTOSIS_OFFSET, },],
        }
        .run(pearson_kurtosis),
        Check {
            function: "scirs2_stats::tests::anova::tukey_hsd (significant at 5%)",
            dataset: "studentized_range_sf",
            expected: &[Expected { finding: "205-scirs2-stats-tukey-hsd", points: expected::TUKEY_FLAG, },],
        }
        .run_on(tukey_verdicts(), |p| tukey_pair(p, |pair| f64::from(u8::from(pair.4)))),
        Check {
            function: "scirs2_stats::kde::KernelDensityEstimate::with_bandwidth",
            dataset: "gaussian_kde",
            expected: &[Expected { finding: "239-scirs2-stats-kde-bandwidth-zero", points: expected::KDE_NO_BANDWIDTH, }, Expected { finding: "239-scirs2-stats-kde-bandwidth-zero", points: expected::KDE_LONG, }, ],
        }
        .run(density_1d),
        Check {
            function: "scirs2_stats::kde::KernelDensityEstimate::with_bandwidth",
            dataset: "gaussian_kde_offset",
            expected: &[],
        }
        .run(density_1d),
        Check {
            function: "scirs2_stats::KernelDensityEstimator (fixed bandwidth)",
            dataset: "gaussian_kde",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_ANY_SIZE, }, Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_ANY_LONG, }, ],
        }
        .run(estimator_1d),
        Check {
            function: "scirs2_stats::KernelDensityEstimator (fixed bandwidth)",
            dataset: "gaussian_kde_offset",
            expected: &[],
        }
        .run(estimator_1d),
        Check {
            function: "scirs2_stats::kernel_density_estimation",
            dataset: "gaussian_kde",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_CALL, }, ],
        }
        .run(one_call_1d),
        Check {
            function: "scirs2_stats::kernel_density_estimation",
            dataset: "gaussian_kde_offset",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_CALL_OFFSET, }, ],
        }
        .run(one_call_1d),
        Check {
            function: "scirs2_stats::kde::KDE2D::with_bandwidths",
            dataset: "gaussian_kde_2d",
            expected: &[],
        }
        .run(density_2d),
        Check {
            function: "scirs2_stats::KernelDensityEstimator (fixed bandwidth)",
            dataset: "gaussian_kde_2d",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_ANY_2D, }, ],
        }
        .run_on(round_kernels(), estimator_2d),
        Check {
            function: "scirs2_stats::normalize_inplace (ddof 0)",
            dataset: "zscore",
            expected: &[Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_SMALL, }, Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_LARGE, }, Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_LONG, },],
        }
        .run(standard_scores),
        Check {
            function: "scirs2_stats::normalize_inplace (ddof 0)",
            dataset: "zscore_offset",
            expected: &[Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_OFFSET, },],
        }
        .run(standard_scores),
        Check {
            function: "scirs2_stats::traits::ContinuousDistribution::ppf (the default)",
            dataset: "rv_continuous_ppf",
            expected: &[Expected { finding: "246-scirs2-stats-default-ppf", points: expected::RV_CONTINUOUS_PPF }],
        }
        .run(user_quantile),
        Check {
            function: "scirs2_stats::bayesian::smc_model_comparison::logsumexp",
            dataset: "logsumexp_near_zero",
            expected: &[],
        }
        .run(|p| Outcome::Value(vec![vec![scirs2_stats::bayesian::smc_model_comparison::logsumexp(&p.inputs["x"])]])),
    ];
    finish("scirs2-stats", &results);
}
