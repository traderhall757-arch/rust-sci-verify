use std::cell::Cell;

use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::{Array1, Array2, ArrayView1, ArrayView2, ArrayViewMut1};
use scirs2_stats::contingency::chi2_contingency;
use scirs2_stats::distributions::multivariate::normal::MultivariateNormal;
use scirs2_stats::distributions::{Beta, ChiSquare, Gamma, Normal, StudentT};
use scirs2_stats::error::StatsResult;
use scirs2_stats::kde::{
    KDE2D, Kernel, KernelDensityEstimate, scott_bandwidth, silverman_bandwidth,
};
use scirs2_stats::spectral_density::{Window, periodogram};
use scirs2_stats::tests::anova::{one_way_anova, tukey_hsd};
use scirs2_stats::tests::ttest::{ttest_1samp, ttest_ind, ttest_rel};
use scirs2_stats::traits::{ContinuousCDF, ContinuousDistribution, Distribution};
use scirs2_stats::{
    BandwidthMethod, KDEConfig, KernelDensityEstimator, KernelType, ModeMethod, chi2_gof,
    chi2_independence, chi2_yates, iqr, iqr_simd, kendalltau, kernel_density_estimation, kurtosis,
    linregress, mann_whitney, mann_whitney_u, mode, normalize_inplace, partial_corrr, pearsonr,
    point_biserialr, skew, spearmanr, tests, wilcoxon, wilcoxon_signed_rank,
};

use crate::expected;
use crate::hypothesis::{
    analysis_of_variance, float_table, goodness_of_fit, independence, mann_whitney_test,
    normal_approximation, one_sample, paired, ranks_without_zeros, signed_rank_test, tukey_pair,
    tukey_points, tukey_verdicts, two_samples, two_sided_ranks, wilcoxon_test, without_ddof,
    without_df,
};
use crate::{verify_copies, verify_tests};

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

/// The crate's tests of a table of counts: `chi2_yates` with the correction, else
/// `chi2_independence`.
fn counts(table: &ArrayView2<i64>, correction: bool) -> StatsResult<(f64, f64)> {
    let r = if correction {
        chi2_yates::<f64, i64>(table)
    } else {
        chi2_independence::<f64, i64>(table)
    };
    r.map(|r| (r.statistic, r.p_value))
}

fn floats(table: &ArrayView2<f64>, correction: bool) -> StatsResult<(f64, f64)> {
    let r = chi2_contingency(table, correction, None);
    r.map(|(statistic, pvalue, _, _)| (statistic, pvalue))
}

fn g_test(table: &ArrayView2<f64>, correction: bool) -> StatsResult<(f64, f64)> {
    let r = chi2_contingency(table, correction, Some("log-likelihood"));
    r.map(|(statistic, pvalue, _, _)| (statistic, pvalue))
}

/// The skewness or the kurtosis on one thread, or the sample for another function of it.
pub(crate) fn of_sample(p: &Point, f: impl Fn(&ArrayView1<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(f(&ArrayView1::from(p.inputs["x"].as_slice())))
}

/// The biased skewness.
fn skewness(p: &Point) -> Outcome {
    of_sample(p, |x| skew(x, true, None))
}

/// The name of the point's interpolation method, by the datasets' code for it.
pub(crate) fn quartile_method(p: &Point) -> &'static str {
    // A small whole number (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let code = p.scalar("method") as usize;
    ["linear", "lower", "higher", "midpoint", "nearest"][code]
}

fn quartile_range(p: &Point) -> Outcome {
    of_sample(p, |x| iqr(x, Some(quartile_method(p))))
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
pub(crate) fn raw_moment(p: &Point, moments: StatsResult<(f64, f64)>) -> Outcome {
    scalar(moments.map(|(mean, variance)| {
        if p.scalar("order") < 1.5 {
            mean
        } else {
            mean * mean + variance
        }
    }))
}

fn moments(d: impl Distribution<f64>) -> (f64, f64) {
    (d.mean(), d.var())
}

/// The points of orders 1 and 2: the crate's distributions have no skewness.
pub(crate) fn two_moments(dataset: &str) -> Dataset {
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

/// The point's `x`, mean and covariance matrix, `repeats` independent copies of the point's block.
pub(crate) fn blocks(p: &Point) -> (Array1<f64>, Array1<f64>, Array2<f64>) {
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
    (x, mean, cov)
}

fn mvn_logpdf(p: &Point) -> Outcome {
    let (x, mean, cov) = blocks(p);
    scalar(MultivariateNormal::new(mean, cov).map(|d| d.logpdf(&x)))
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

/// Densities at the points of `gaussian_kde`: `f(sample, bandwidth, places)`.
pub(crate) fn density_1d(p: &Point, f: impl Fn(&[f64], f64, &[f64]) -> Vec<f64>) -> Outcome {
    Outcome::Value(vec![f(&repeated(p), p.scalar("h"), &p.inputs["xq"])])
}

fn from_estimate(x: &[f64], h: f64, places: &[f64]) -> Vec<f64> {
    KernelDensityEstimate::with_bandwidth(x, h, Kernel::Gaussian).evaluate_batch(places)
}

fn densities(r: StatsResult<Array1<f64>>) -> Outcome {
    match r {
        Ok(d) => Outcome::Value(vec![d.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The same for the estimators of any number of dimensions.
pub(crate) fn estimator_1d(
    p: &Point,
    f: impl Fn(&Array2<f64>, f64, &Array2<f64>) -> StatsResult<Array1<f64>>,
) -> Outcome {
    let places = column(p.inputs["xq"].clone());
    densities(f(&column(repeated(p)), p.scalar("h"), &places))
}

/// The configuration that lets the estimator use the bandwidth it is given.
pub(crate) fn as_given() -> KDEConfig {
    KDEConfig {
        bandwidth_method: BandwidthMethod::Fixed,
        ..KDEConfig::default()
    }
}

/// The density at the point's place in any number of dimensions, for the point's kernel.
pub(crate) fn places_in_space(
    p: &Point,
    f: impl Fn(KernelType, &Array2<f64>, f64, &Array2<f64>) -> StatsResult<Array1<f64>>,
) -> Outcome {
    // Small whole numbers (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let [dim, code] = ["dim", "kernel"].map(|k| p.scalar(k) as usize);
    let kernel = [
        KernelType::Gaussian,
        KernelType::Epanechnikov,
        KernelType::Uniform,
        KernelType::Triangular,
        KernelType::Cosine,
    ][code]
        .clone();
    let [data, place] = ["x", "q"].map(|k| {
        let v = p.inputs[k].clone();
        Array2::from_shape_vec((v.len() / dim, dim), v).expect("points")
    });
    densities(f(kernel, &data, p.scalar("h"), &place))
}

fn fixed_bandwidth(data: &Array2<f64>, h: f64, places: &Array2<f64>) -> StatsResult<Array1<f64>> {
    any_kernel(KernelType::Gaussian, data, h, places)
}

fn any_kernel(
    kernel: KernelType,
    data: &Array2<f64>,
    h: f64,
    places: &Array2<f64>,
) -> StatsResult<Array1<f64>> {
    let mut kde = KernelDensityEstimator::new(kernel, h, as_given());
    kde.fit(&data.view())?;
    kde.score_samples(&places.view())
}

fn one_call(data: &Array2<f64>, h: f64, places: &Array2<f64>) -> StatsResult<Array1<f64>> {
    let kernel = Some(KernelType::Gaussian);
    kernel_density_estimation(&data.view(), &places.view(), kernel, Some(h))
}

/// Densities in the plane: `f([x, y], [hx, hy])` gives the density at a place.
pub(crate) fn density_2d<D: Fn(f64, f64) -> f64>(
    p: &Point,
    f: impl Fn([&[f64]; 2], [f64; 2]) -> StatsResult<D>,
) -> Outcome {
    let [x, y, xq, yq] = ["x", "y", "xq", "yq"].map(|k| p.inputs[k].as_slice());
    match f([x, y], ["hx", "hy"].map(|k| p.scalar(k))) {
        Ok(d) => Outcome::Value(vec![xq.iter().zip(yq).map(|(a, b)| d(*a, *b)).collect()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn in_the_plane(
    [x, y]: [&[f64]; 2],
    [hx, hy]: [f64; 2],
) -> StatsResult<impl Fn(f64, f64) -> f64 + use<>> {
    let kde = KDE2D::with_bandwidths(x, y, hx, hy, Kernel::Gaussian)?;
    Ok(move |a, b| kde.evaluate(a, b))
}

/// The two-dimensional points with one bandwidth, all that the estimator for any number of
/// dimensions takes.
pub(crate) fn round_kernels() -> Dataset {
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

pub(crate) fn estimator_2d(
    p: &Point,
    f: impl Fn(&Array2<f64>, f64, &Array2<f64>) -> StatsResult<Array1<f64>>,
) -> Outcome {
    let [data, places] = [["x", "y"], ["xq", "yq"]].map(|k| {
        let [a, b] = k.map(|k| &p.inputs[k]);
        Array2::from_shape_fn((a.len(), 2), |(i, j)| if j == 0 { a[i] } else { b[i] })
    });
    densities(f(&data, p.scalar("hx"), &places))
}

/// Pearson's kurtosis with the biased moments.
fn pearson_kurtosis(p: &Point) -> Outcome {
    of_sample(p, |x| kurtosis(x, false, true, None))
}

/// The standard scores of `x` repeated `repeats` times with the population
/// standard deviation (ddof 0): those of the first period, as in the dataset.
pub(crate) fn standard_scores(
    p: &Point,
    normalize: impl Fn(&mut ArrayViewMut1<f64>, usize) -> StatsResult<()>,
) -> Outcome {
    let x = &p.inputs["x"];
    // A whole number of at most 1e5 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let mut z = Array1::from(x.repeat(p.scalar("repeats") as usize));
    match normalize(&mut z.view_mut(), 0) {
        Ok(()) => Outcome::Value(vec![z.iter().take(x.len()).copied().collect()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A distribution of the user's own, which gives the crate its cdf alone, as
/// `scipy.stats.rv_continuous` with `_cdf`; `ppf` is the trait's default. Counts the
/// calls of the cdf: the default doubles its bracket until the cdf passes p, with no
/// limit, so an endless search ends in a panic, which counts as a wrong answer.
pub(crate) struct User(integrands::UserDistribution, Cell<u32>);

/// Far above what the search can use: a bracket reaches infinity after 1,021
/// doublings, and 100 halvings follow.
const MOST_CALLS: u32 = 10_000;

impl User {
    /// The point's distribution.
    pub(crate) fn new(p: &Point) -> User {
        User::of(p.scalar("kind"), p.scalar("scale"))
    }

    pub(crate) fn of(kind: f64, scale: f64) -> User {
        User(integrands::UserDistribution::new(kind, scale), Cell::new(0))
    }

    /// The distribution, for one more evaluation.
    pub(crate) fn counted(&self) -> &integrands::UserDistribution {
        self.1.set(self.1.get() + 1);
        assert!(self.1.get() <= MOST_CALLS, "the search does not end");
        &self.0
    }
}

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
        self.counted().cdf(x)
    }
}

/// `scipy.stats.rv_continuous.ppf(p, scale=scale)`.
fn user_quantile(p: &Point) -> Outcome {
    scalar(User::new(p).ppf(p.scalar("p")))
}

#[test]
fn scirs2_stats_matches_reference() {
    let mut results = vec![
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
        .run(|p| independence(p, counts)),
        Check {
            function: "scirs2_stats::chi2_independence, chi2_yates",
            dataset: "chi2_contingency_near",
            expected: &[Expected {
                finding: "192-scirs2-stats-chi2-near-independence",
                points: expected::CONTINGENCY_NEAR,
            }],
        }
        .run(|p| independence(p, counts)),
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
        .run(|p| float_table(p, floats)),
        Check {
            function: "scirs2_stats::contingency::chi2_contingency",
            dataset: "chi2_contingency_near",
            expected: &[Expected {
                finding: "192-scirs2-stats-chi2-near-independence",
                points: expected::CONTINGENCY_NEAR,
            }],
        }
        .run(|p| float_table(p, floats)),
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
        .run(|p| two_samples(p, ttest_ind)),
        Check {
            function: "scirs2_stats::ttest_ind",
            dataset: "ttest_ind_offset",
            expected: &[Expected {
                finding: "191-scirs2-stats-ttest-offset",
                points: expected::TTEST_OFFSET,
            }],
        }
        .run(|p| two_samples(p, ttest_ind)),
        Check {
            function: "scirs2_stats::ttest_ind",
            dataset: "ttest_ind_constant",
            expected: &[Expected {
                finding: "190-scirs2-stats-undefined-tests",
                points: expected::TTEST_CONSTANT,
            }],
        }
        .run(|p| without_df(two_samples(p, ttest_ind))),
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
            two_sided_ranks(),
            |p| wilcoxon_test(p, wilcoxon),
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
            ranks_without_zeros(),
            |p| signed_rank_test(p, wilcoxon_signed_rank),
        ),
        Check {
            function: "scirs2_stats::tests::anova::tukey_hsd (p-value)",
            dataset: "studentized_range_sf",
            expected: &[Expected {
                finding: "205-scirs2-stats-tukey-hsd",
                points: expected::TUKEY_HSD,
            }],
        }
        // More groups are an error, as `tukey_hsd` documents.
        .run_on(tukey_points(6.0, 1000.0), |p| tukey_pair(p, tukey_hsd, |pair| pair.3)),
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
            raw_moment(
                p,
                Normal::new(p.scalar("loc"), p.scalar("scale")).map(moments),
            )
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
                StudentT::new(p.scalar("df"), p.scalar("loc"), p.scalar("scale")).map(moments),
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
        .run(|p| one_sample(p, ttest_1samp)),
        Check {
            function: "scirs2_stats::chi2_gof",
            dataset: "chisquare",
            expected: &[Expected { finding: "187-scirs2-stats-chi-square-cdf", points: expected::CHI2_GOF, },],
        }
        .run_on(without_ddof(), |p| goodness_of_fit(p, chi2_gof)),
        Check {
            function: "scirs2_stats::mann_whitney (p-value)",
            dataset: "mannwhitneyu",
            expected: &[Expected { finding: "221-scirs2-stats-mann-whitney", points: expected::MANN_WHITNEY_TIES, }, Expected { finding: "221-scirs2-stats-mann-whitney", points: expected::MANN_WHITNEY_SIDE, }, Expected { finding: "221-scirs2-stats-mann-whitney", points: expected::MANN_WHITNEY_CONTINUITY, },],
        }
        .run_on(normal_approximation(), |p| {
            mann_whitney_test(p, |x, y, side, correction| {
                mann_whitney(x, y, side, correction).map(|(_, pvalue)| pvalue)
            })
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
        .run_on(tukey_verdicts(tukey_points(6.0, 1000.0)), |p| tukey_pair(p, tukey_hsd, |pair| f64::from(u8::from(pair.4)))),
        Check {
            function: "scirs2_stats::contingency::chi2_contingency (G-test)",
            dataset: "chi2_contingency_g",
            expected: &[
                Expected {
                    finding: "187-scirs2-stats-chi-square-cdf",
                    points: expected::G_TEST_TAIL,
                },
                Expected {
                    finding: "190-scirs2-stats-undefined-tests",
                    points: expected::G_TEST_EMPTY,
                },
                Expected {
                    finding: "309-scirs2-stats-g-test",
                    points: expected::G_TEST,
                },
            ],
        }
        .run(|p| float_table(p, g_test)),
        Check {
            function: "scirs2_stats::distributions::ChiSquare::cdf (at df = 2a)",
            dataset: "gamma_cdf",
            expected: &[Expected { finding: "187-scirs2-stats-chi-square-cdf", points: expected::CHI2_CDF }],
        }
        .run(|p| {
            let d = ChiSquare::new(2.0 * p.scalar("a"), 0.0, 1.0);
            scalar(d.map(|d| d.cdf(2.0 * p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::distributions::ChiSquare::sf (at df = 2a)",
            dataset: "gamma_sf",
            expected: &[Expected { finding: "306-scirs2-stats-chi-square-sf", points: expected::CHI2_SF }],
        }
        .run(|p| {
            let d = ChiSquare::new(2.0 * p.scalar("a"), 0.0, 1.0);
            scalar(d.map(|d| d.sf(2.0 * p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::ttest_rel",
            dataset: "ttest_1samp",
            expected: &[Expected { finding: "188-scirs2-stats-ttest-tail", points: expected::TTEST_1SAMP }],
        }
        .run(|p| paired(p, ttest_rel)),
        Check {
            function: "scirs2_stats::tests::ttest_rel",
            dataset: "ttest_1samp",
            expected: &[
                Expected {
                    finding: "305-scirs2-stats-tests-module-ttest",
                    points: expected::TTEST_REL_SIDE,
                },
                Expected {
                    finding: "188-scirs2-stats-ttest-tail",
                    points: expected::TTEST_REL_TAIL,
                },
            ],
        }
        .run(|p| paired(p, tests::ttest_rel)),
        Check {
            function: "scirs2_stats::tests::ttest_ind",
            dataset: "ttest_ind",
            expected: &[
                Expected {
                    finding: "305-scirs2-stats-tests-module-ttest",
                    points: expected::TTEST_IND_SIDE,
                },
                Expected {
                    finding: "188-scirs2-stats-ttest-tail",
                    points: expected::TTEST_IND_TAIL,
                },
                Expected {
                    finding: "189-scirs2-stats-ttest-size",
                    points: expected::TTEST_SIZE,
                },
            ],
        }
        .run(|p| two_samples(p, tests::ttest_ind)),
        Check {
            function: "scirs2_stats::mann_whitney_u (p-value)",
            dataset: "mannwhitneyu",
            expected: &[Expected { finding: "307-scirs2-stats-mann-whitney-u", points: expected::MANN_WHITNEY_U }],
        }
        .run_on(normal_approximation(), |p| {
            mann_whitney_test(p, |x, y, side, correction| {
                mann_whitney_u(x, y, side, correction).map(|r| r.pvalue)
            })
        }),
        Check {
            function: "scirs2_stats::one_way_anova",
            dataset: "f_oneway",
            expected: &[Expected { finding: "308-scirs2-stats-one-way-anova", points: expected::ANOVA }],
        }
        .run(|p| analysis_of_variance(p, one_way_anova)),
        Check {
            function: "scirs2_stats::kde::KernelDensityEstimate::with_bandwidth",
            dataset: "gaussian_kde",
            expected: &[Expected { finding: "239-scirs2-stats-kde-bandwidth-zero", points: expected::KDE_NO_BANDWIDTH, }, Expected { finding: "239-scirs2-stats-kde-bandwidth-zero", points: expected::KDE_LONG, }, ],
        }
        .run(|p| density_1d(p, from_estimate)),
        Check {
            function: "scirs2_stats::kde::KernelDensityEstimate::with_bandwidth",
            dataset: "gaussian_kde_offset",
            expected: &[],
        }
        .run(|p| density_1d(p, from_estimate)),
        Check {
            function: "scirs2_stats::KernelDensityEstimator (fixed bandwidth)",
            dataset: "gaussian_kde",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_ANY_SIZE, }, Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_ANY_LONG, }, ],
        }
        .run(|p| estimator_1d(p, fixed_bandwidth)),
        Check {
            function: "scirs2_stats::KernelDensityEstimator (fixed bandwidth)",
            dataset: "gaussian_kde_offset",
            expected: &[],
        }
        .run(|p| estimator_1d(p, fixed_bandwidth)),
        Check {
            function: "scirs2_stats::kernel_density_estimation",
            dataset: "gaussian_kde",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_CALL, }, ],
        }
        .run(|p| estimator_1d(p, one_call)),
        Check {
            function: "scirs2_stats::kernel_density_estimation",
            dataset: "gaussian_kde_offset",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_CALL_OFFSET, }, ],
        }
        .run(|p| estimator_1d(p, one_call)),
        Check {
            function: "scirs2_stats::kde::KDE2D::with_bandwidths",
            dataset: "gaussian_kde_2d",
            expected: &[],
        }
        .run(|p| density_2d(p, in_the_plane)),
        Check {
            function: "scirs2_stats::KernelDensityEstimator (fixed bandwidth)",
            dataset: "gaussian_kde_2d",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KDE_ANY_2D, }, ],
        }
        .run_on(round_kernels(), |p| estimator_2d(p, fixed_bandwidth)),
        Check {
            function: "scirs2_stats::normalize_inplace (ddof 0)",
            dataset: "zscore",
            expected: &[Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_SMALL, }, Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_LARGE, }, Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_LONG, },],
        }
        .run(|p| standard_scores(p, normalize_inplace)),
        Check {
            function: "scirs2_stats::normalize_inplace (ddof 0)",
            dataset: "zscore_offset",
            expected: &[Expected { finding: "223-scirs2-stats-normalize-inplace", points: expected::ZSCORE_OFFSET, },],
        }
        .run(|p| standard_scores(p, normalize_inplace)),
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
        Check {
            function: "scirs2_stats::distributions::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[Expected { finding: "310-scirs2-stats-beta-cdf", points: expected::BETA_CDF }],
        }
        .run(|p| {
            let d = Beta::new(p.scalar("a"), p.scalar("b"), 0.0, 1.0);
            scalar(d.map(|d| d.cdf(p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::distributions::Beta::sf",
            dataset: "beta_sf",
            expected: &[Expected { finding: "310-scirs2-stats-beta-cdf", points: expected::BETA_SF }],
        }
        .run(|p| {
            let d = Beta::new(p.scalar("a"), p.scalar("b"), 0.0, 1.0);
            scalar(d.map(|d| d.sf(p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::distributions::Beta::ppf",
            dataset: "betaincinv",
            expected: &[Expected { finding: "201-scirs2-stats-beta-isf", points: expected::BETA_PPF }],
        }
        .run(|p| {
            let d = Beta::new(p.scalar("a"), p.scalar("b"), 0.0, 1.0);
            scalar(d.and_then(|d| d.ppf(p.scalar("p"))))
        }),
        Check {
            function: "scirs2_stats::KernelDensityEstimator (fixed bandwidth)",
            dataset: "kernel_density",
            expected: &[Expected { finding: "240-scirs2-stats-kernel-density-estimator", points: expected::KERNEL_DENSITY }],
        }
        .run(|p| places_in_space(p, any_kernel)),
        Check {
            function: "scirs2_stats::kde::silverman_bandwidth, scott_bandwidth",
            dataset: "bandwidth_rules",
            expected: &[Expected { finding: "239-scirs2-stats-kde-bandwidth-zero", points: expected::BANDWIDTH_RULES }],
        }
        .run(|p| {
            let x = &p.inputs["x"];
            Outcome::Value(vec![vec![silverman_bandwidth(x)], vec![scott_bandwidth(x)]])
        }),
    ];
    results.extend(verify_copies::correlations());
    results.extend(verify_tests::tests());
    results.extend(verify_copies::undefined_tests());
    // Last, because the endless loops go on in the background. The mutation jobs, which set this variable, leave them out: no
    // mutant of our code can change the release, and each has only 20 s.
    if std::env::var_os("RSV_TEST_TIME_LIMIT_SECS").is_none() {
        results.extend(verify_tests::endless());
        results.extend(verify_copies::endless());
    }
    finish("scirs2-stats", &results);
}
