use std::time::Duration;

use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};

use crate::expected;

mod properties;
use statrs::density::DensityError;
use statrs::density::kde::kde_pdf;
use statrs::density::knn::knn_pdf;
use statrs::distribution::{
    Bernoulli, Beta, Binomial, Categorical, Cauchy, Chi, ChiSquared, Continuous, ContinuousCDF,
    Dirac, Dirichlet, Discrete, DiscreteCDF, DiscreteUniform, Empirical, Erlang, Exp,
    FisherSnedecor, Gamma, Geometric, Gumbel, Hypergeometric, InverseGamma, Laplace, Levy,
    LogNormal, Multinomial, MultivariateNormal, MultivariateStudent, NegativeBinomial, Normal,
    Pareto, Poisson, StudentsT, Triangular, Uniform, Weibull,
};
use statrs::function::{beta, erf, factorial, gamma, logistic};
use statrs::statistics::{
    Accumulate, Data, Distribution, Max, Min, Mode, OnlineSkewness, OrderStatistics,
    RankTieBreaker, Statistics, VarianceN,
};
use statrs::stats_tests::anderson_darling::anderson_darling;
use statrs::stats_tests::chisquare::chisquare;
use statrs::stats_tests::f_oneway::f_oneway;
use statrs::stats_tests::fisher::fishers_exact_with_odds_ratio;
use statrs::stats_tests::ks_test::{
    KSOneSampleAlternativeMethod, KSTwoSampleAlternativeMethod, ks_onesample, ks_twosample,
};
use statrs::stats_tests::mannwhitneyu::{MannWhitneyUMethod, mannwhitneyu};
use statrs::stats_tests::skewtest::skewtest;
use statrs::stats_tests::ttest_onesample::ttest_onesample;
use statrs::stats_tests::{Alternative, NaNPolicy};

/// The points of the gammaln dataset where Gamma(x) is positive or x is a pole.
/// statrs documents `ln_gamma` as the logarithm of Gamma, not of |Gamma|, so
/// where Gamma(x) < 0 (x < 0 with an odd floor) its NaN is its documented
/// answer and those points are not run. The report counts only these points,
/// and its grid line says so.
fn gamma_not_negative() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "gammaln").unwrap_or_else(|e| panic!("gammaln: {e}"));
    data.points.retain(|p| {
        let x = p.scalar("x");
        x > 0.0 || p.tags.contains(&harness::Tag::Pole) || x.floor().rem_euclid(2.0) == 0.0
    });
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the gammaln grid where Gamma(x) > 0 or x is a pole, {} of its points \
         (statrs's ln_gamma is the logarithm of Gamma, not of |Gamma|). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The standard normal distribution (the reference data has mean 0, sd 1).
fn standard_normal() -> Normal {
    Normal::new(0.0, 1.0).expect("valid parameters")
}

/// How long one point of a time-limited check may take. A correct answer
/// takes microseconds; the limit only has to tell an endless loop apart on a
/// busy CI machine.
const TIME_LIMIT: Duration = Duration::from_secs(5);

/// Student's t with `df` degrees of freedom (the reference data has location
/// 0, scale 1).
fn students_t(df: f64) -> StudentsT {
    StudentsT::new(0.0, 1.0, df).expect("valid parameters")
}

/// The normal distribution with the point's `loc` and `scale`.
fn normal(p: &Point) -> Normal {
    Normal::new(p.scalar("loc"), p.scalar("scale")).expect("valid parameters")
}

/// The raw moment E[X^n], n = 1, 2 or 3, from the distribution's mean, variance and skewness, or
/// an error where the crate returns `None` for one of them.
fn raw_moment(p: &Point, d: &impl Distribution<f64>) -> Outcome {
    let order = p.scalar("order");
    let moment = || {
        let mean = d.mean()?;
        if order < 1.5 {
            return Some(mean);
        }
        let variance = d.variance()?;
        if order < 2.5 {
            return Some(mean * mean + variance);
        }
        let third_central = d.skewness()? * variance * variance.sqrt();
        Some(mean * (mean * mean + 3.0 * variance) + third_central)
    };
    moment().map_or_else(|| Outcome::Error("None".to_string()), Outcome::scalar)
}

/// How often the point's block is repeated, and the matrix with the block `name` that often on
/// its diagonal.
fn block_diagonal(p: &Point, name: &str) -> (usize, Vec<f64>) {
    // At most 400 (the generator's grid).
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let repeats = p.scalar("repeats") as usize;
    let block = p.inputs["x"].len();
    let dim = block * repeats;
    let mut matrix = vec![0.0; dim * dim];
    for (copy, i, j) in
        (0..repeats).flat_map(|c| (0..block * block).map(move |k| (c, k / block, k % block)))
    {
        matrix[(copy * block + i) * dim + copy * block + j] = p.inputs[name][i * block + j];
    }
    (repeats, matrix)
}

/// The log-density of `repeats` independent copies of the point's block.
fn mvn_ln_pdf(p: &Point) -> Outcome {
    let (repeats, cov) = block_diagonal(p, "cov");
    match MultivariateNormal::new(p.inputs["mean"].repeat(repeats), cov) {
        Ok(d) => {
            // The crate's own vector type, without naming nalgebra as a dependency.
            let mut x = d.mu().clone();
            x.copy_from_slice(&p.inputs["x"].repeat(repeats));
            Outcome::scalar(d.ln_pdf(&x))
        }
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The gamma distribution with shape `a` and rate 1 (the reference data's
/// parametrisation).
fn gamma_dist(a: f64) -> Gamma {
    Gamma::new(a, 1.0).expect("valid parameters")
}

/// Chi-squared with `df = 2a` degrees of freedom: X is chi-squared(2a) exactly
/// when X / 2 is gamma(a, rate 1), so the gamma datasets check it at 2x (cdf,
/// sf) and through half its quantile (ppf). Doubling is exact for every grid
/// value (none is above 1e300); halving is exact except for the lowest bit of
/// a subnormal quantile, where errors are judged relative to 2.2e-308 anyway.
fn chi_squared(a: f64) -> ChiSquared {
    ChiSquared::new(2.0 * a).expect("valid parameters")
}

/// The inverse gamma distribution with shape `a` and rate 1 (the reference
/// data's parametrisation).
fn inverse_gamma(a: f64) -> InverseGamma {
    InverseGamma::new(a, 1.0).expect("valid parameters")
}

/// The log-density of the multivariate t distribution of `repeats` copies of the point's block.
fn mvt_ln_pdf(p: &Point) -> Outcome {
    let (repeats, shape) = block_diagonal(p, "shape");
    match MultivariateStudent::new(p.inputs["loc"].repeat(repeats), shape, p.scalar("df")) {
        Ok(d) => {
            let mut x = d.location().clone();
            x.copy_from_slice(&p.inputs["x"].repeat(repeats));
            Outcome::scalar(d.ln_pdf(&x))
        }
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The log-density of the Dirichlet distribution with the point's parameters.
fn dirichlet_ln_pdf(p: &Point) -> Outcome {
    let d = Dirichlet::new(p.inputs["alpha"].clone()).expect("valid parameters");
    let mut x = d.alpha().clone();
    x.copy_from_slice(&p.inputs["x"]);
    Outcome::scalar(d.ln_pdf(&x))
}

/// The variance of the multivariate t distribution in one dimension: the second moment of a
/// `t_moment` point with location 0. The shape matrix holds the square of the scale.
fn mvt_variance(p: &Point) -> Outcome {
    let scale = p.scalar("scale");
    let d = MultivariateStudent::new(vec![0.0], vec![scale * scale], p.scalar("df"));
    match d.expect("valid parameters").variance() {
        Some(v) => Outcome::scalar(v[(0, 0)]),
        None => Outcome::Error("None".to_string()),
    }
}

/// The chi distribution with `k` degrees of freedom (an integer in the data).
fn chi(k: f64) -> Chi {
    assert!(
        k.fract() == 0.0 && k >= 1.0,
        "chi data has a non-integer k: {k}"
    );
    Chi::new(k as u64).expect("valid parameters")
}

/// The Weibull distribution with shape `k` and scale `lambda` (a power of two
/// in the data).
fn weibull(k: f64, lambda: f64) -> Weibull {
    Weibull::new(k, lambda).expect("valid parameters")
}

/// The log-normal distribution with location `mu` and scale `sigma`.
fn lognormal(mu: f64, sigma: f64) -> LogNormal {
    LogNormal::new(mu, sigma).expect("valid parameters")
}

/// The Pareto distribution with scale `xm` (a power of two in the data) and
/// shape `alpha`; statrs takes the scale first.
fn pareto(alpha: f64, xm: f64) -> Pareto {
    Pareto::new(xm, alpha).expect("valid parameters")
}

/// The Gumbel distribution with location `mu` and scale `beta` (a power of two
/// in the data).
fn gumbel(mu: f64, beta: f64) -> Gumbel {
    Gumbel::new(mu, beta).expect("valid parameters")
}

/// The Laplace distribution with location `mu` and scale `b` (a power of two in
/// the data).
fn laplace(mu: f64, b: f64) -> Laplace {
    Laplace::new(mu, b).expect("valid parameters")
}

/// The Cauchy distribution with location `mu` and scale `b` (a power of two in
/// the data).
fn cauchy(mu: f64, b: f64) -> Cauchy {
    Cauchy::new(mu, b).expect("valid parameters")
}

/// The Levy distribution with location `mu` and scale `c` (a power of two in the
/// data).
fn levy(mu: f64, c: f64) -> Levy {
    Levy::new(mu, c).expect("valid parameters")
}

/// The Poisson distribution with rate `lambda`.
fn poisson(lambda: f64) -> Poisson {
    Poisson::new(lambda).expect("valid parameters")
}

/// The binomial distribution with `n` trials (a count of the data) and
/// success probability `p`.
fn binomial(n: f64, p: f64) -> Binomial {
    Binomial::new(p, count(n)).expect("valid parameters")
}

/// The geometric distribution (trials up to the first success) with success
/// probability `p`.
fn geometric(p: f64) -> Geometric {
    Geometric::new(p).expect("valid parameters")
}

/// The negative binomial distribution (failures before the `r`-th success)
/// with success probability `p`.
fn negative_binomial(r: f64, p: f64) -> NegativeBinomial {
    NegativeBinomial::new(r, p).expect("valid parameters")
}

/// The hypergeometric distribution: `draws` without replacement from
/// `population` items, `successes` of them successes (all counts of the data).
fn hypergeometric(p: &harness::Point) -> Hypergeometric {
    Hypergeometric::new(
        count(p.scalar("N")),
        count(p.scalar("K")),
        count(p.scalar("n")),
    )
    .expect("valid parameters")
}

/// The discrete uniform distribution on the whole numbers `a..=b` (both ends
/// of the data).
fn discrete_uniform(p: &harness::Point) -> DiscreteUniform {
    DiscreteUniform::new(whole(p.scalar("a")), whole(p.scalar("b"))).expect("valid parameters")
}

/// The triangular distribution with minimum `a`, maximum `b` and mode `c`.
fn triangular(p: &harness::Point) -> Triangular {
    Triangular::new(p.scalar("a"), p.scalar("b"), p.scalar("c")).expect("valid parameters")
}

/// The continuous uniform distribution on `[a, b]`.
fn uniform(p: &harness::Point) -> Uniform {
    Uniform::new(p.scalar("a"), p.scalar("b")).expect("valid parameters")
}

/// The categorical distribution on 0..n-1 with the point's (unnormalised)
/// weight vector `w`.
fn categorical(p: &harness::Point) -> Categorical {
    Categorical::new(&p.inputs["w"]).expect("valid parameters")
}

/// statrs's `Multinomial::pmf` (`log` false) or `ln_pmf` (`log` true) at the
/// point's count vector `x`, for `n` trials and the (unnormalised) weight
/// vector `w`. The counts are whole numbers below 2^64, all exact `u64`
/// values (some above `count`'s 1e18: their sum passes `u64::MAX`).
fn multinomial(p: &harness::Point, log: bool) -> f64 {
    let dist =
        Multinomial::new(p.inputs["w"].clone(), count(p.scalar("n"))).expect("valid parameters");
    let x: Vec<u64> = p.inputs["x"]
        .iter()
        .map(|&c| {
            assert!(
                c.fract() == 0.0 && (0.0..2f64.powi(64)).contains(&c),
                "count vector has a value that is not a u64: {c}"
            );
            c as u64
        })
        .collect();
    if log {
        dist.ln_pmf(&x.into())
    } else {
        dist.pmf(&x.into())
    }
}

/// The Dirac distribution: a point mass at `v` (finite or infinite).
fn dirac(v: f64) -> Dirac {
    Dirac::new(v).expect("valid parameters")
}

/// The empirical distribution of the point's sample `s` (every value has
/// probability 1/n; ties add up).
fn empirical(p: &harness::Point) -> Empirical {
    p.inputs["s"].iter().copied().collect()
}

/// The Bernoulli distribution (one trial) with success probability `p`.
fn bernoulli(p: f64) -> Bernoulli {
    Bernoulli::new(p).expect("valid parameters")
}

/// A whole number of the data as statrs's `i64`. The data holds whole-number
/// doubles from -2^63 to 2^63 - 1024 (the largest double below 2^63), all
/// exact `i64` values.
fn whole(x: f64) -> i64 {
    assert!(
        x.fract() == 0.0 && (-(2f64.powi(63))..2f64.powi(63)).contains(&x),
        "whole-number data has a value that is not an i64: {x}"
    );
    x as i64
}

/// A count `k` of the data as statrs's `u64`. The data holds whole numbers up
/// to 1e18, all exact as doubles and below `u64::MAX`.
fn count(k: f64) -> u64 {
    assert!(
        k.fract() == 0.0 && (0.0..=1e18).contains(&k),
        "count data has a value that is not a whole number up to 1e18: {k}"
    );
    k as u64
}

/// The points of the binom dataset with whole n and k from 0 to 1e18, the
/// arguments statrs's integer `binomial` takes. The report counts only these
/// points, and its grid line says so.
fn whole_binom() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "binom").unwrap_or_else(|e| panic!("binom: {e}"));
    let fits = |v: f64| v.fract() == 0.0 && (0.0..=1e18).contains(&v);
    data.points
        .retain(|p| fits(p.scalar("n")) && fits(p.scalar("k")));
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the binom grid with whole n and k from 0 to 1e18, {} of its points \
         (statrs's binomial takes u64 arguments). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The exponential distribution with rate 1 (the reference data's).
fn exponential() -> Exp {
    Exp::new(1.0).expect("valid parameters")
}

/// The points of a gamma dataset whose shape `a` is a whole number, the shapes
/// an Erlang distribution can have (1, 2, 3, 5, 10, 20, 50, 100, 1e3, 1e4, 1e5
/// and 1e6; `gamma_pdf` has nine more). The report counts only these points, and its
/// grid line says so.
fn integer_shapes(name: &str) -> Dataset {
    let shapes = if name == "gamma_pdf" {
        "1, 2, 3, 5, 10, 20, 50, 100, 143, 144, 150, 160, 161, 200, 1e3, 1e4, 1e5, 1e6, 1e8, 1e10, 1e15"
    } else {
        "1, 2, 3, 5, 10, 20, 50, 100, 1e3, 1e4, 1e5, 1e6"
    };
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{name}: {e}"));
    data.points.retain(|p| p.scalar("a").fract() == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the whole-number shapes of the {name} grid (a = {shapes}), {} of its points. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The points of `t_moment` that a variance alone gives: order 2 and location 0. The report
/// counts only these, and its grid line says so.
fn second_moments_at_zero() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "t_moment").unwrap_or_else(|e| panic!("t_moment: {e}"));
    data.points
        .retain(|p| p.inputs["order"] == [2.0] && p.inputs["loc"] == [0.0]);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the t_moment grid with order 2 and location 0, {} of its points. The full \
         grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The Erlang distribution with shape `a` (a whole number) and rate 1; the
/// gamma distribution with the same parameters.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "`a` is a whole number from 1 to 1e15 (`integer_shapes`)"
)]
fn erlang(a: f64) -> Erlang {
    Erlang::new(a as u64, 1.0).expect("valid parameters")
}

/// The beta distribution with shapes `a` and `b` (on [0, 1], as in the
/// reference data).
fn beta_dist(a: f64, b: f64) -> Beta {
    Beta::new(a, b).expect("valid parameters")
}

/// The F distribution with `d1` and `d2` degrees of freedom.
fn fisher_snedecor(d1: f64, d2: f64) -> FisherSnedecor {
    FisherSnedecor::new(d1, d2).expect("valid parameters")
}

/// The alternative hypothesis coded as in the reference data: -1 less,
/// 0 two-sided, 1 greater.
fn alternative(code: f64) -> Alternative {
    match code {
        -1.0 => Alternative::Less,
        0.0 => Alternative::TwoSided,
        1.0 => Alternative::Greater,
        _ => panic!("alternative code {code}"),
    }
}

/// The Mann-Whitney method of a point's method code (see the dataset header).
fn mwu_method(code: f64) -> MannWhitneyUMethod {
    match code {
        0.0 => MannWhitneyUMethod::Automatic,
        1.0 => MannWhitneyUMethod::Exact,
        2.0 => MannWhitneyUMethod::AsymptoticInclContinuityCorrection,
        3.0 => MannWhitneyUMethod::AsymptoticExclContinuityCorrection,
        _ => panic!("method code {code}"),
    }
}

/// The one-sample Kolmogorov-Smirnov method of a point's method code (see the
/// dataset header).
fn ks_method(code: f64) -> KSOneSampleAlternativeMethod {
    match code {
        0.0 => KSOneSampleAlternativeMethod::Less,
        1.0 => KSOneSampleAlternativeMethod::Greater,
        2.0 => KSOneSampleAlternativeMethod::TwoSidedExact,
        3.0 => KSOneSampleAlternativeMethod::TwoSidedAsymptotic,
        4.0 => KSOneSampleAlternativeMethod::TwoSidedApproximate,
        _ => panic!("method code {code}"),
    }
}

/// The two-sample Kolmogorov-Smirnov method of a point's method code (see the
/// dataset header).
fn ks2_method(code: f64) -> KSTwoSampleAlternativeMethod {
    match code {
        0.0 => KSTwoSampleAlternativeMethod::LessAsymptotic,
        1.0 => KSTwoSampleAlternativeMethod::GreaterAsymptotic,
        2.0 => KSTwoSampleAlternativeMethod::TwoSidedExact,
        3.0 => KSTwoSampleAlternativeMethod::TwoSidedAsymptotic,
        _ => panic!("method code {code}"),
    }
}

/// Turns a test's `(statistic, p-value)` result into the two outputs.
fn statistic_and_pvalue<E: std::fmt::Debug>(r: Result<(f64, f64), E>) -> Outcome {
    match r {
        Ok((statistic, pvalue)) => Outcome::Value(vec![vec![statistic], vec![pvalue]]),
        Err(e) => Outcome::Error(format!("{e:?}")),
    }
}

/// The counts of a chisquare point (whole numbers in the data).
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "the counts are whole numbers from 0 to about 1e6"
)]
fn counts(p: &harness::Point) -> Vec<usize> {
    p.inputs["f_obs"].iter().map(|&c| c as usize).collect()
}

/// The `ddof` of a chisquare point (0 or 1 in the data).
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "ddof is 0 or 1"
)]
fn ddof(p: &harness::Point) -> usize {
    p.scalar("ddof") as usize
}

/// The points of the chisquare dataset whose expected frequencies are all
/// equal, the ones statrs assumes when `f_exp` is `None`. The report counts
/// only these points, and its grid line says so.
fn equal_expected() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "chisquare").unwrap_or_else(|e| panic!("chisquare: {e}"));
    // Exactly equal: the generator gives every category the same double.
    data.points.retain(|p| {
        let first = p.inputs["f_exp"][0].to_bits();
        p.inputs["f_exp"].iter().all(|e| e.to_bits() == first)
    });
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the chisquare grid with equal expected frequencies, {} of its points, \
         run with f_exp = None. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The groups of an f_oneway point: `x` split by `sizes`.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "the group sizes are whole numbers from 2 to 30"
)]
fn groups(p: &harness::Point) -> Vec<Vec<f64>> {
    let mut rest = p.inputs["x"].as_slice();
    p.inputs["sizes"]
        .iter()
        .map(|&size| {
            let (group, tail) = rest.split_at(size as usize);
            rest = tail;
            group.to_vec()
        })
        .collect()
}

/// Evaluates `f` at the point's degrees of freedom and argument `x` (or `p`).
fn f_dist(p: &harness::Point, arg: &str, f: impl Fn(&FisherSnedecor, f64) -> f64) -> Outcome {
    Outcome::scalar(f(
        &fisher_snedecor(p.scalar("d1"), p.scalar("d2")),
        p.scalar(arg),
    ))
}

/// The densities, or the first error.
fn densities(d: impl Iterator<Item = Result<f64, DensityError>>) -> Outcome {
    match d.collect() {
        Ok(d) => Outcome::Value(vec![d]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The density at every place with the bandwidth as the search radius. The crate's kernel is as
/// wide as the distance of the farthest sample value within that radius.
fn density_1d(p: &harness::Point) -> Outcome {
    let samples: Vec<[f64; 1]> = p.inputs["x"].iter().map(|v| [*v]).collect();
    let place = |q: &f64| kde_pdf(&[*q], &samples, Some(p.scalar("h")));
    densities(p.inputs["xq"].iter().map(place))
}

fn density_2d(p: &harness::Point) -> Outcome {
    let [samples, places] = [["x", "y"], ["xq", "yq"]].map(|k| pairs(p, k));
    let place = |q: &[f64; 2]| kde_pdf(q, &samples, Some(p.scalar("hx")));
    densities(places.iter().map(place))
}

/// The density at the place `q` from the neighbours within `h`, in 1, 2 or 3 dimensions.
fn density_from_neighbours(p: &harness::Point) -> Outcome {
    fn at<const D: usize>(p: &harness::Point) -> Result<f64, DensityError>
    where
        [f64; D]: statrs::density::Container,
    {
        let place = |v: &[f64]| <[f64; D]>::try_from(v).expect("dim numbers");
        let samples: Vec<_> = p.inputs["x"].chunks(D).map(place).collect();
        knn_pdf(&place(&p.inputs["q"]), &samples, Some(p.scalar("h")))
    }
    let density = match p.inputs["q"].len() {
        1 => at::<1>(p),
        2 => at::<2>(p),
        _ => at::<3>(p),
    };
    match density {
        Ok(d) => Outcome::scalar(d),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn pairs(p: &harness::Point, names: [&str; 2]) -> Vec<[f64; 2]> {
    let [a, b] = names.map(|k| &p.inputs[k]);
    a.iter().zip(b).map(|(a, b)| [*a, *b]).collect()
}

/// Whether a value of the sample lies at distance h from every place.
fn neighbour_1d(p: &harness::Point) -> bool {
    let (x, h) = (&p.inputs["x"], p.scalar("h"));
    let near = |q: &f64| x.iter().any(|v| (v - q).abs().total_cmp(&h).is_eq());
    h > 0.0 && p.inputs["xq"].iter().all(near)
}

/// As [`neighbour_1d`], for a kernel of the same width in both directions.
fn neighbour_2d(p: &harness::Point) -> bool {
    let (samples, h) = (pairs(p, ["x", "y"]), p.scalar("hx"));
    let near = |q: &[f64; 2]| {
        let mut distances = samples.iter().map(|v| (v[0] - q[0]).hypot(v[1] - q[1]));
        distances.any(|d| d.total_cmp(&h).is_eq())
    };
    h.total_cmp(&p.scalar("hy")).is_eq() && pairs(p, ["xq", "yq"]).iter().all(near)
}

/// The points of a kernel density dataset where the crate's estimator is defined to give the same
/// density: its kernel is as wide as the distance of the farthest value within the
/// bandwidth, which is the bandwidth itself where a value lies at that distance.
fn at_bandwidth(name: &str, neighbour: fn(&harness::Point) -> bool) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{e}"));
    data.points.retain(neighbour);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points where a sample value lies at distance h from every place, {} of them: the crate's kernel is as \
         wide as the distance of the farthest value within the bandwidth. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The skewness accumulated over the sample, one value after the other.
fn online_skewness(p: &harness::Point) -> Outcome {
    let x = p.inputs["x"].iter().copied();
    match x
        .fold(OnlineSkewness::default(), OnlineSkewness::push)
        .skewness()
    {
        Some(v) => Outcome::scalar(v),
        None => Outcome::Error("None".into()),
    }
}

/// The geometric mean of `x` repeated `repeats` times.
fn geometric_mean(p: &harness::Point) -> Outcome {
    let repeats = usize::try_from(count(p.scalar("repeats"))).expect("at most 1e6");
    Outcome::scalar(p.inputs["x"].repeat(repeats).geometric_mean())
}

/// The harmonic mean of the point's pattern repeated as often as it says.
fn harmonic_mean(p: &harness::Point) -> Outcome {
    let repeats = usize::try_from(count(p.scalar("repeats"))).expect("at most 1e6");
    Outcome::scalar(p.inputs["x"].repeat(repeats).harmonic_mean())
}

/// The ranks of `x` with the dataset's method code (`_RANK_METHODS` in
/// `reference/rsv_reference/functions.py`) as the crate's tie breaker.
fn ranks(p: &harness::Point) -> Outcome {
    let tie_breaker = match p.scalar("method") {
        0.0 => RankTieBreaker::Average,
        1.0 => RankTieBreaker::Min,
        2.0 => RankTieBreaker::Max,
        _ => RankTieBreaker::First,
    };
    Outcome::Value(vec![Data::new(p.inputs["x"].clone()).ranks(tie_breaker)])
}

/// A distribution of the user's own, which gives statrs its cdf and sf, as
/// `scipy.stats.rv_continuous` with `_cdf` and `_sf`; `inverse_cdf` is the
/// trait's default.
struct User(integrands::UserDistribution);

impl Min<f64> for User {
    fn min(&self) -> f64 {
        self.0.support().0
    }
}

impl Max<f64> for User {
    fn max(&self) -> f64 {
        self.0.support().1
    }
}

impl ContinuousCDF<f64, f64> for User {
    fn cdf(&self, x: f64) -> f64 {
        self.0.cdf(x)
    }

    fn sf(&self, x: f64) -> f64 {
        self.0.sf(x)
    }
}

/// `scipy.stats.rv_continuous.ppf(p, scale=scale)`: `try_inverse_cdf` is
/// `inverse_cdf` with a way to refuse a p outside [0, 1].
fn user_quantile(p: &Point) -> Outcome {
    let d = User(integrands::UserDistribution::new(
        p.scalar("kind"),
        p.scalar("scale"),
    ));
    match d.try_inverse_cdf(p.scalar("p")) {
        Ok(x) => Outcome::scalar(x),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The entry (i, j) of the covariance matrix.
fn dirichlet_covariance(p: &harness::Point) -> Outcome {
    let d = Dirichlet::new(p.inputs["alpha"].clone()).expect("valid parameters");
    let covariance = VarianceN::variance(&d).expect("always given");
    let [i, j] = ["i", "j"].map(|k| usize::try_from(count(p.scalar(k))).expect("an index"));
    Outcome::scalar(covariance[(i, j)])
}

fn hypergeometric_mode(p: &harness::Point) -> Outcome {
    // Whole numbers below 2^64, exact as doubles.
    let [population, successes, draws] = ["N", "K", "n"].map(|k| p.scalar(k) as u64);
    let d = Hypergeometric::new(population, successes, draws).expect("valid parameters");
    Outcome::scalar(d.mode().expect("always given") as f64)
}

fn discrete_uniform_moments(p: &harness::Point) -> Outcome {
    let d = discrete_uniform(p);
    let moments = [d.mean(), d.variance(), d.mode().map(|m| m as f64)];
    Outcome::Value(
        moments
            .iter()
            .map(|m| vec![m.expect("always given")])
            .collect(),
    )
}

/// A negative binomial distribution that waits for no success.
fn no_successes(p: &harness::Point) -> Outcome {
    let d = negative_binomial(0.0, p.scalar("p"));
    let k = count(p.scalar("k"));
    let quantile = d.inverse_cdf(p.scalar("q")) as f64;
    Outcome::Value(
        [d.pmf(k), d.cdf(k), d.sf(k), quantile]
            .map(|v| vec![v])
            .to_vec(),
    )
}

#[test]
fn statrs_matches_reference() {
    let mut results = vec![
        // First, and in child processes: the two-sided asymptotic method never
        // returns where the statistic is 0 or nearly 0 (finding 054), and a
        // child that loops is killed, unlike an abandoned thread.
        Check {
            function: "statrs::stats_tests::ks_test::ks_twosample",
            dataset: "ks_2samp",
            expected: &[Expected {
                finding: "054-statrs-ks-twosample",
                points: expected::KS_2SAMP,
            }],
        }
        .run_isolated("verify::statrs_matches_reference", TIME_LIMIT, |p| {
            statistic_and_pvalue(ks_twosample(
                p.inputs["x"].clone(),
                p.inputs["y"].clone(),
                ks2_method(p.scalar("method")),
                NaNPolicy::Error,
            ))
        }),
        // Second, also in child processes: its own bisection doubles a lower
        // bound from -2 while the cdf stays above p, which never ends where
        // -inf values carry more than p (finding 080); a looping child is
        // killed instead of leaving a busy thread for the checks after it.
        Check {
            function: "statrs::distribution::Empirical::inverse_cdf",
            dataset: "empirical_ppf",
            expected: &[Expected {
                finding: "080-statrs-empirical-inverse-cdf",
                points: expected::EMPIRICAL_PPF,
            }],
        }
        .run_isolated("verify::statrs_matches_reference", TIME_LIMIT, |p| {
            Outcome::scalar(empirical(p).inverse_cdf(p.scalar("p")))
        }),
    ];
    // Third, in child processes too: the property round trips of the
    // distributions whose `inverse_cdf` loops (StudentsT, Dirac, Empirical,
    // Beta, FisherSnedecor; findings 011, 079, 080, 020, 022).
    results.extend(properties::isolated());
    results.extend([
        Check {
            function: "statrs::function::gamma::gamma",
            dataset: "gamma",
            expected: &[Expected {
                finding: "003-statrs-gamma",
                points: expected::GAMMA,
            }],
        }
        .run(|p| Outcome::scalar(gamma::gamma(p.scalar("x")))),
        Check {
            function: "statrs::function::gamma::ln_gamma",
            dataset: "gammaln",
            expected: &[Expected {
                finding: "030-statrs-ln-gamma",
                points: expected::LN_GAMMA,
            }],
        }
        .run_on(gamma_not_negative(), |p| {
            Outcome::scalar(gamma::ln_gamma(p.scalar("x")))
        }),
        Check {
            function: "statrs::function::gamma::digamma",
            dataset: "digamma",
            expected: &[Expected {
                finding: "031-statrs-digamma",
                points: expected::DIGAMMA,
            }],
        }
        .run(|p| Outcome::scalar(gamma::digamma(p.scalar("x")))),
        Check {
            function: "statrs::function::gamma::gamma_lr",
            dataset: "gammainc",
            expected: &[
                Expected {
                    finding: "032-statrs-gamma-lr-zero",
                    points: expected::GAMMA_LR_ZERO,
                },
                Expected {
                    finding: "012-statrs-gamma-cdf",
                    points: expected::GAMMA_LR,
                },
            ],
        }
        .run(|p| Outcome::scalar(gamma::gamma_lr(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "statrs::function::gamma::gamma_lr",
            dataset: "gammainc_large",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::GAMMA_LR_LARGE,
            }],
        }
        .run(|p| Outcome::scalar(gamma::gamma_lr(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "statrs::function::beta::beta_reg",
            dataset: "betainc",
            expected: &[Expected {
                finding: "019-statrs-beta-cdf",
                points: expected::BETA_REG,
            }],
        }
        .run(|p| Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "statrs::function::beta::beta_reg",
            dataset: "betainc_large",
            expected: &[Expected {
                finding: "019-statrs-beta-cdf",
                points: expected::BETA_REG_LARGE,
            }],
        }
        .run(|p| Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "statrs::function::beta::beta_reg",
            dataset: "betainc_switch",
            expected: &[Expected {
                finding: "019-statrs-beta-cdf",
                points: expected::BETA_REG_SWITCH,
            }],
        }
        .run(|p| Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "statrs::function::erf::erfc",
            dataset: "erfc",
            expected: &[Expected {
                finding: "004-statrs-erfc",
                points: expected::ERFC,
            }],
        }
        .run(|p| Outcome::scalar(erf::erfc(p.scalar("x")))),
        Check {
            function: "statrs::function::beta::ln_beta",
            dataset: "betaln",
            expected: &[
                Expected {
                    finding: "115-statrs-ln-beta",
                    points: expected::LN_BETA,
                },
                Expected {
                    finding: "150-statrs-ln-gamma-subnormal",
                    points: expected::LN_BETA_SUBNORMAL,
                },
            ],
        }
        .run(|p| Outcome::scalar(beta::ln_beta(p.scalar("a"), p.scalar("b")))),
        Check {
            function: "statrs::function::beta::beta",
            dataset: "beta",
            expected: &[Expected {
                finding: "139-statrs-beta",
                points: expected::BETA,
            }],
        }
        .run(|p| Outcome::scalar(beta::beta(p.scalar("a"), p.scalar("b")))),
        Check {
            function: "statrs::function::erf::erf_inv",
            dataset: "erfinv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(erf::erf_inv(p.scalar("p")))),
        Check {
            function: "statrs::function::logistic::logistic",
            dataset: "expit",
            expected: &[Expected {
                finding: "084-statrs-logistic",
                points: expected::LOGISTIC,
            }],
        }
        .run(|p| Outcome::scalar(logistic::logistic(p.scalar("x")))),
        Check {
            function: "statrs::function::logistic::logit",
            dataset: "logit",
            expected: &[Expected {
                finding: "142-statrs-logit-near-half",
                points: expected::LOGIT,
            }],
        }
        .run(|p| Outcome::scalar(logistic::logit(p.scalar("p")))),
        Check {
            function: "statrs::function::factorial::factorial",
            dataset: "factorial",
            expected: &[],
        }
        .run(|p| Outcome::scalar(factorial::factorial(count(p.scalar("n"))))),
        Check {
            function: "statrs::function::factorial::binomial",
            dataset: "binom",
            expected: &[Expected {
                finding: "153-statrs-binomial",
                points: expected::BINOMIAL_COEFFICIENT,
            }],
        }
        .run_on(whole_binom(), |p| {
            Outcome::scalar(factorial::binomial(
                count(p.scalar("n")),
                count(p.scalar("k")),
            ))
        }),
        Check {
            function: "statrs::function::factorial::ln_binomial",
            dataset: "log_binom",
            expected: &[Expected {
                finding: "287-statrs-ln-binomial",
                points: expected::LN_BINOMIAL,
            }],
        }
        .run(|p| {
            Outcome::scalar(factorial::ln_binomial(
                count(p.scalar("n")),
                count(p.scalar("k")),
            ))
        }),
        // `multinomial` calls it.
        Check {
            function: "statrs::function::factorial::checked_multinomial",
            dataset: "multinomial_coefficient",
            expected: &[Expected {
                finding: "288-statrs-multinomial-coefficient",
                points: expected::MULTINOMIAL_COEFFICIENT,
            }],
        }
        .run(|p| {
            let x: Vec<u64> = p.inputs["x"].iter().copied().map(count).collect();
            match factorial::checked_multinomial(x.iter().sum(), &x) {
                Some(y) => Outcome::scalar(y),
                None => Outcome::Error("None".to_owned()),
            }
        }),
        Check {
            function: "statrs::distribution::Normal::cdf",
            dataset: "norm_cdf",
            expected: &[Expected {
                finding: "009-statrs-normal",
                points: expected::NORMAL_CDF,
            }],
        }
        .run(|p| Outcome::scalar(standard_normal().cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Normal::sf",
            dataset: "norm_sf",
            expected: &[Expected {
                finding: "009-statrs-normal",
                points: expected::NORMAL_SF,
            }],
        }
        .run(|p| Outcome::scalar(standard_normal().sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Normal::inverse_cdf",
            dataset: "norm_ppf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(standard_normal().inverse_cdf(p.scalar("p")))),
        Check {
            function: "statrs::distribution::Normal, mean, variance and skewness",
            dataset: "norm_moment",
            expected: &[],
        }
        .run(|p| raw_moment(p, &normal(p))),
        Check {
            function: "statrs::distribution::StudentsT, mean, variance and skewness",
            dataset: "t_moment",
            expected: &[Expected {
                finding: "212-statrs-students-t-variance",
                points: expected::T_VARIANCE,
            }],
        }
        .run(|p| {
            let d = StudentsT::new(p.scalar("loc"), p.scalar("scale"), p.scalar("df"));
            raw_moment(p, &d.expect("valid parameters"))
        }),
        Check {
            function: "statrs::distribution::Normal::inverse_cdf (interval)",
            dataset: "norm_interval",
            expected: &[],
        }
        .run(|p| {
            let c = p.scalar("confidence");
            let limits = [(1.0 - c) / 2.0, (1.0 + c) / 2.0].map(|q| vec![normal(p).inverse_cdf(q)]);
            Outcome::Value(limits.to_vec())
        }),
        Check {
            function: "statrs::distribution::MultivariateNormal::ln_pdf",
            dataset: "multivariate_normal_logpdf",
            expected: &[Expected {
                finding: "137-statrs-multivariate-normal-ln-pdf",
                points: expected::MVN_LN_PDF,
            }],
        }
        .run(mvn_ln_pdf),
        Check {
            function: "statrs::distribution::MultivariateNormal::ln_pdf",
            dataset: "multivariate_normal_logpdf_near",
            expected: &[Expected {
                finding: "211-statrs-multivariate-normal-three-variables",
                points: expected::MVN_LN_PDF_NEAR,
            }],
        }
        .run(mvn_ln_pdf),
        Check {
            function: "statrs::distribution::Exp::pdf",
            dataset: "expon_pdf",
            expected: &[Expected {
                finding: "279-statrs-exp-pdf",
                points: expected::EXP_PDF,
            }],
        }
        .run(|p| {
            let d = Exp::new(p.scalar("rate")).expect("valid parameters");
            Outcome::scalar(d.pdf(p.scalar("x")))
        }),
        Check {
            function: "statrs::distribution::InverseGamma::pdf",
            dataset: "invgamma_pdf",
            expected: &[Expected {
                finding: "280-statrs-inverse-gamma-pdf",
                points: expected::INVGAMMA_PDF,
            }],
        }
        .run(|p| Outcome::scalar(inverse_gamma(p.scalar("a")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Chi::pdf",
            dataset: "chi_pdf",
            expected: &[
                Expected {
                    finding: "281-statrs-chi-pdf",
                    points: expected::CHI_PDF,
                },
                Expected {
                    finding: "289-statrs-density-at-zero",
                    points: expected::CHI_PDF_AT_ZERO,
                },
            ],
        }
        .run(|p| Outcome::scalar(chi(p.scalar("k")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::FisherSnedecor::pdf",
            dataset: "f_pdf",
            expected: &[
                Expected {
                    finding: "282-statrs-fisher-snedecor-pdf",
                    points: expected::F_PDF,
                },
                Expected {
                    finding: "289-statrs-density-at-zero",
                    points: expected::F_PDF_AT_ZERO,
                },
            ],
        }
        .run(|p| {
            let d = fisher_snedecor(p.scalar("d1"), p.scalar("d2"));
            Outcome::scalar(d.pdf(p.scalar("x")))
        }),
        Check {
            function: "statrs::distribution::Dirichlet::ln_pdf",
            dataset: "dirichlet_logpdf",
            expected: &[Expected {
                finding: "283-statrs-dirichlet-ln-pdf",
                points: expected::DIRICHLET_LN_PDF,
            }],
        }
        .run(dirichlet_ln_pdf),
        Check {
            function: "statrs::distribution::MultivariateStudent::ln_pdf",
            dataset: "multivariate_t_logpdf",
            expected: &[Expected {
                finding: "284-statrs-multivariate-student-ln-pdf",
                points: expected::MVT_LN_PDF,
            }],
        }
        .run(mvt_ln_pdf),
        Check {
            function: "statrs::distribution::MultivariateStudent::variance",
            dataset: "t_moment",
            expected: &[Expected {
                finding: "285-statrs-multivariate-student-variance",
                points: expected::MVT_VARIANCE,
            }],
        }
        .run_on(second_moments_at_zero(), mvt_variance),
        Check {
            function: "statrs::distribution::Normal::pdf",
            dataset: "norm_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(standard_normal().pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Normal::ln_pdf",
            dataset: "norm_logpdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(standard_normal().ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::StudentsT::pdf",
            dataset: "t_pdf",
            expected: &[
                Expected {
                    finding: "083-statrs-students-t-pdf",
                    points: expected::T_PDF,
                },
                Expected {
                    finding: "163-statrs-students-t-pdf-digits",
                    points: expected::T_PDF_LN_GAMMA,
                },
            ],
        }
        .run(|p| Outcome::scalar(students_t(p.scalar("df")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::StudentsT::ln_pdf",
            dataset: "t_logpdf",
            expected: &[
                Expected {
                    finding: "083-statrs-students-t-pdf",
                    points: expected::T_LOGPDF,
                },
                Expected {
                    finding: "163-statrs-students-t-pdf-digits",
                    points: expected::T_LOGPDF_LN_GAMMA,
                },
            ],
        }
        .run(|p| Outcome::scalar(students_t(p.scalar("df")).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[
                Expected {
                    finding: "082-statrs-chi-squared-pdf",
                    points: expected::GAMMA_PDF_WHOLE,
                },
                Expected {
                    finding: "082-statrs-chi-squared-pdf",
                    points: expected::GAMMA_PDF_FRACTIONAL,
                },
                Expected {
                    finding: "162-statrs-gamma-ln-pdf",
                    points: expected::GAMMA_PDF_LOG_WHOLE,
                },
                Expected {
                    finding: "162-statrs-gamma-ln-pdf",
                    points: expected::GAMMA_PDF_LOG_FRACTIONAL,
                },
            ],
        }
        .run(|p| Outcome::scalar(gamma_dist(p.scalar("a")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::ChiSquared::pdf",
            dataset: "chi2_pdf",
            expected: &[
                Expected {
                    finding: "082-statrs-chi-squared-pdf",
                    points: expected::CHI2_PDF,
                },
                Expected {
                    finding: "162-statrs-gamma-ln-pdf",
                    points: expected::CHI2_PDF_LOG,
                },
            ],
        }
        .run(|p| {
            let d = ChiSquared::new(p.scalar("df")).expect("valid parameters");
            Outcome::scalar(d.pdf(p.scalar("x")))
        }),
        // Erlang's density is `Gamma`'s, for whole-number shapes.
        Check {
            function: "statrs::distribution::Erlang::pdf",
            dataset: "gamma_pdf",
            expected: &[
                Expected {
                    finding: "082-statrs-chi-squared-pdf",
                    points: expected::GAMMA_PDF_WHOLE,
                },
                Expected {
                    finding: "162-statrs-gamma-ln-pdf",
                    points: expected::GAMMA_PDF_LOG_WHOLE,
                },
            ],
        }
        .run_on(integer_shapes("gamma_pdf"), |p| {
            Outcome::scalar(erlang(p.scalar("a")).pdf(p.scalar("x")))
        }),
        Check {
            function: "statrs::distribution::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[Expected {
                finding: "164-statrs-beta-pdf",
                points: expected::BETA_PDF,
            }],
        }
        .run(|p| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::StudentsT::cdf",
            dataset: "t_cdf",
            expected: &[Expected {
                finding: "010-statrs-students-t",
                points: expected::T_CDF,
            }],
        }
        .run(|p| Outcome::scalar(students_t(p.scalar("df")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::StudentsT::sf",
            dataset: "t_sf",
            expected: &[Expected {
                finding: "010-statrs-students-t",
                points: expected::T_SF,
            }],
        }
        .run(|p| Outcome::scalar(students_t(p.scalar("df")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::GAMMA_CDF,
            }],
        }
        .run(|p| Outcome::scalar(gamma_dist(p.scalar("a")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Gamma::sf",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::GAMMA_SF,
            }],
        }
        .run(|p| Outcome::scalar(gamma_dist(p.scalar("a")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::ChiSquared::cdf",
            dataset: "gamma_cdf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::GAMMA_CDF,
            }],
        }
        .run(|p| Outcome::scalar(chi_squared(p.scalar("a")).cdf(2.0 * p.scalar("x")))),
        Check {
            function: "statrs::distribution::ChiSquared::sf",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::GAMMA_SF,
            }],
        }
        .run(|p| Outcome::scalar(chi_squared(p.scalar("a")).sf(2.0 * p.scalar("x")))),
        // Time-limited although no point is known to hang: the series and
        // continued fraction inside `cdf` have no iteration limit. Before
        // `t_ppf`, whose abandoned threads would compete for the CPU.
        Check {
            function: "statrs::distribution::Gamma::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[
                Expected {
                    finding: "013-statrs-gamma-inverse-cdf",
                    points: expected::GAMMA_PPF_WHOLE,
                },
                Expected {
                    finding: "013-statrs-gamma-inverse-cdf",
                    points: expected::GAMMA_PPF_FRACTIONAL,
                },
            ],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(gamma_dist(p.scalar("a")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::ChiSquared::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[Expected {
                finding: "013-statrs-gamma-inverse-cdf",
                points: expected::CHI2_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(chi_squared(p.scalar("a")).inverse_cdf(p.scalar("p")) / 2.0)
        }),
        Check {
            function: "statrs::distribution::InverseGamma::cdf",
            dataset: "invgamma_cdf",
            expected: &[
                Expected {
                    finding: "012-statrs-gamma-cdf",
                    points: expected::INVGAMMA_CDF,
                },
                Expected {
                    finding: "024-statrs-inverse-gamma-cdf",
                    points: expected::INVGAMMA_TINY_X,
                },
            ],
        }
        .run(|p| Outcome::scalar(inverse_gamma(p.scalar("a")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::InverseGamma::sf",
            dataset: "invgamma_sf",
            expected: &[
                Expected {
                    finding: "012-statrs-gamma-cdf",
                    points: expected::INVGAMMA_SF,
                },
                Expected {
                    finding: "024-statrs-inverse-gamma-cdf",
                    points: expected::INVGAMMA_TINY_X,
                },
            ],
        }
        .run(|p| Outcome::scalar(inverse_gamma(p.scalar("a")).sf(p.scalar("x")))),
        // Time-limited like `Gamma::inverse_cdf`: the series and continued
        // fraction inside `cdf` have no iteration limit.
        Check {
            function: "statrs::distribution::InverseGamma::inverse_cdf",
            dataset: "invgamma_ppf",
            expected: &[Expected {
                finding: "025-statrs-inverse-gamma-inverse-cdf",
                points: expected::INVGAMMA_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(inverse_gamma(p.scalar("a")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Chi::cdf",
            dataset: "chi_cdf",
            expected: &[
                Expected {
                    finding: "012-statrs-gamma-cdf",
                    points: expected::CHI_CDF,
                },
                Expected {
                    finding: "035-statrs-chi-cdf",
                    points: expected::CHI_SQUARE_RANGE,
                },
                Expected {
                    finding: "035-statrs-chi-cdf",
                    points: expected::CHI_CDF_SUBNORMAL_SQUARE,
                },
            ],
        }
        .run(|p| Outcome::scalar(chi(p.scalar("k")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Chi::sf",
            dataset: "chi_sf",
            expected: &[
                Expected {
                    finding: "012-statrs-gamma-cdf",
                    points: expected::CHI_SF,
                },
                Expected {
                    finding: "035-statrs-chi-cdf",
                    points: expected::CHI_SQUARE_RANGE,
                },
            ],
        }
        .run(|p| Outcome::scalar(chi(p.scalar("k")).sf(p.scalar("x")))),
        // Time-limited like `InverseGamma::inverse_cdf`: the same search, and
        // `cdf`'s series and continued fraction have no iteration limit.
        Check {
            function: "statrs::distribution::Chi::inverse_cdf",
            dataset: "chi_ppf",
            expected: &[Expected {
                finding: "036-statrs-chi-inverse-cdf",
                points: expected::CHI_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(chi(p.scalar("k")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Weibull::cdf",
            dataset: "weibull_cdf",
            expected: &[Expected {
                finding: "037-statrs-weibull-cdf",
                points: expected::WEIBULL_CDF,
            }],
        }
        .run(|p| Outcome::scalar(weibull(p.scalar("k"), p.scalar("lambda")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Weibull::sf",
            dataset: "weibull_sf",
            expected: &[Expected {
                finding: "037-statrs-weibull-cdf",
                points: expected::WEIBULL_SF,
            }],
        }
        .run(|p| Outcome::scalar(weibull(p.scalar("k"), p.scalar("lambda")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Weibull::inverse_cdf",
            dataset: "weibull_ppf",
            expected: &[Expected {
                finding: "038-statrs-weibull-inverse-cdf",
                points: expected::WEIBULL_PPF,
            }],
        }
        .run(|p| {
            Outcome::scalar(weibull(p.scalar("k"), p.scalar("lambda")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Pareto::cdf",
            dataset: "pareto_cdf",
            expected: &[Expected {
                finding: "040-statrs-pareto-cdf",
                points: expected::PARETO_CDF,
            }],
        }
        .run(|p| Outcome::scalar(pareto(p.scalar("alpha"), p.scalar("xm")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Pareto::sf",
            dataset: "pareto_sf",
            expected: &[Expected {
                finding: "040-statrs-pareto-cdf",
                points: expected::PARETO_SF,
            }],
        }
        .run(|p| Outcome::scalar(pareto(p.scalar("alpha"), p.scalar("xm")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Pareto::inverse_cdf",
            dataset: "pareto_ppf",
            expected: &[Expected {
                finding: "041-statrs-pareto-inverse-cdf",
                points: expected::PARETO_PPF,
            }],
        }
        .run(|p| {
            Outcome::scalar(pareto(p.scalar("alpha"), p.scalar("xm")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Gumbel::cdf",
            dataset: "gumbel_cdf",
            expected: &[Expected {
                finding: "042-statrs-gumbel-cdf",
                points: expected::GUMBEL_CDF,
            }],
        }
        .run(|p| Outcome::scalar(gumbel(p.scalar("mu"), p.scalar("beta")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Gumbel::sf",
            dataset: "gumbel_sf",
            expected: &[Expected {
                finding: "042-statrs-gumbel-cdf",
                points: expected::GUMBEL_SF,
            }],
        }
        .run(|p| Outcome::scalar(gumbel(p.scalar("mu"), p.scalar("beta")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Gumbel::inverse_cdf",
            dataset: "gumbel_ppf",
            expected: &[Expected {
                finding: "043-statrs-gumbel-inverse-cdf",
                points: expected::GUMBEL_PPF,
            }],
        }
        .run(|p| {
            Outcome::scalar(gumbel(p.scalar("mu"), p.scalar("beta")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Laplace::cdf",
            dataset: "laplace_cdf",
            expected: &[Expected {
                finding: "044-statrs-laplace-cdf",
                points: expected::LAPLACE_CDF,
            }],
        }
        .run(|p| Outcome::scalar(laplace(p.scalar("mu"), p.scalar("b")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Laplace::sf",
            dataset: "laplace_sf",
            expected: &[Expected {
                finding: "044-statrs-laplace-cdf",
                points: expected::LAPLACE_SF,
            }],
        }
        .run(|p| Outcome::scalar(laplace(p.scalar("mu"), p.scalar("b")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Laplace::inverse_cdf",
            dataset: "laplace_ppf",
            expected: &[Expected {
                finding: "045-statrs-laplace-inverse-cdf",
                points: expected::LAPLACE_PPF,
            }],
        }
        .run(|p| {
            Outcome::scalar(laplace(p.scalar("mu"), p.scalar("b")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Cauchy::cdf",
            dataset: "cauchy_cdf",
            expected: &[Expected {
                finding: "046-statrs-cauchy-cdf",
                points: expected::CAUCHY_CDF,
            }],
        }
        .run(|p| Outcome::scalar(cauchy(p.scalar("mu"), p.scalar("b")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Cauchy::sf",
            dataset: "cauchy_sf",
            expected: &[Expected {
                finding: "046-statrs-cauchy-cdf",
                points: expected::CAUCHY_SF,
            }],
        }
        .run(|p| Outcome::scalar(cauchy(p.scalar("mu"), p.scalar("b")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Cauchy::inverse_cdf",
            dataset: "cauchy_ppf",
            expected: &[Expected {
                finding: "047-statrs-cauchy-inverse-cdf",
                points: expected::CAUCHY_PPF,
            }],
        }
        .run(|p| Outcome::scalar(cauchy(p.scalar("mu"), p.scalar("b")).inverse_cdf(p.scalar("p")))),
        Check {
            function: "statrs::distribution::Levy::cdf",
            dataset: "levy_cdf",
            expected: &[Expected {
                finding: "048-statrs-levy-cdf",
                points: expected::LEVY_CDF,
            }],
        }
        .run(|p| Outcome::scalar(levy(p.scalar("mu"), p.scalar("c")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Levy::sf",
            dataset: "levy_sf",
            expected: &[Expected {
                finding: "048-statrs-levy-cdf",
                points: expected::LEVY_SF,
            }],
        }
        .run(|p| Outcome::scalar(levy(p.scalar("mu"), p.scalar("c")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Levy::inverse_cdf",
            dataset: "levy_ppf",
            expected: &[Expected {
                finding: "049-statrs-levy-inverse-cdf",
                points: expected::LEVY_PPF,
            }],
        }
        .run(|p| Outcome::scalar(levy(p.scalar("mu"), p.scalar("c")).inverse_cdf(p.scalar("p")))),
        Check {
            function: "statrs::distribution::Poisson::pmf",
            dataset: "poisson_pmf",
            expected: &[Expected {
                finding: "065-statrs-poisson-pmf",
                points: expected::POISSON_PMF,
            }],
        }
        .run(|p| Outcome::scalar(poisson(p.scalar("lambda")).pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Poisson::ln_pmf",
            dataset: "poisson_logpmf",
            expected: &[Expected {
                finding: "065-statrs-poisson-pmf",
                points: expected::POISSON_LOGPMF,
            }],
        }
        .run(|p| Outcome::scalar(poisson(p.scalar("lambda")).ln_pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Poisson::cdf",
            dataset: "poisson_cdf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::POISSON_CDF,
            }],
        }
        .run(|p| Outcome::scalar(poisson(p.scalar("lambda")).cdf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Poisson::sf",
            dataset: "poisson_sf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::POISSON_SF,
            }],
        }
        .run(|p| Outcome::scalar(poisson(p.scalar("lambda")).sf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Binomial::pmf",
            dataset: "binom_pmf",
            expected: &[Expected {
                finding: "067-statrs-binomial",
                points: expected::BINOM_PMF,
            }],
        }
        .run(|p| Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Binomial::ln_pmf",
            dataset: "binom_logpmf",
            expected: &[Expected {
                finding: "067-statrs-binomial",
                points: expected::BINOM_LOGPMF,
            }],
        }
        .run(|p| {
            Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).ln_pmf(count(p.scalar("k"))))
        }),
        Check {
            function: "statrs::distribution::Binomial::cdf",
            dataset: "binom_cdf",
            expected: &[
                Expected {
                    finding: "019-statrs-beta-cdf",
                    points: expected::BINOM_CDF,
                },
                Expected {
                    finding: "067-statrs-binomial",
                    points: expected::BINOM_CDF_ROUNDED,
                },
            ],
        }
        .run(|p| Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).cdf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Binomial::sf",
            dataset: "binom_sf",
            expected: &[Expected {
                finding: "019-statrs-beta-cdf",
                points: expected::BINOM_SF,
            }],
        }
        .run(|p| Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).sf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Binomial::inverse_cdf",
            dataset: "binom_ppf",
            expected: &[Expected {
                finding: "066-statrs-poisson-inverse-cdf",
                points: expected::BINOM_PPF,
            }],
        }
        .run(|p| {
            let q = p.scalar("q");
            Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).inverse_cdf(q) as f64)
        }),
        Check {
            function: "statrs::distribution::Geometric::pmf",
            dataset: "geom_pmf",
            expected: &[Expected {
                finding: "068-statrs-geometric",
                points: expected::GEOM_PMF,
            }],
        }
        .run(|p| Outcome::scalar(geometric(p.scalar("p")).pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Geometric::ln_pmf",
            dataset: "geom_logpmf",
            expected: &[Expected {
                finding: "068-statrs-geometric",
                points: expected::GEOM_LOGPMF,
            }],
        }
        .run(|p| Outcome::scalar(geometric(p.scalar("p")).ln_pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Geometric::cdf",
            dataset: "geom_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(geometric(p.scalar("p")).cdf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Geometric::sf",
            dataset: "geom_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(geometric(p.scalar("p")).sf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Geometric::inverse_cdf",
            dataset: "geom_ppf",
            expected: &[
                Expected {
                    finding: "068-statrs-geometric",
                    points: expected::GEOM_PPF,
                },
                Expected {
                    finding: "069-statrs-discrete-inverse-cdf-at-one",
                    points: expected::GEOM_PPF_AT_ONE,
                },
            ],
        }
        .run(|p| Outcome::scalar(geometric(p.scalar("p")).inverse_cdf(p.scalar("q")) as f64)),
        Check {
            function: "statrs::distribution::NegativeBinomial::pmf",
            dataset: "nbinom_pmf",
            expected: &[Expected {
                finding: "070-statrs-negative-binomial",
                points: expected::NBINOM_PMF,
            }],
        }
        .run(|p| {
            let k = count(p.scalar("k"));
            Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).pmf(k))
        }),
        Check {
            function: "statrs::distribution::NegativeBinomial::ln_pmf",
            dataset: "nbinom_logpmf",
            expected: &[Expected {
                finding: "070-statrs-negative-binomial",
                points: expected::NBINOM_LOGPMF,
            }],
        }
        .run(|p| {
            let k = count(p.scalar("k"));
            Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).ln_pmf(k))
        }),
        Check {
            function: "statrs::distribution::NegativeBinomial::cdf",
            dataset: "nbinom_cdf",
            expected: &[Expected {
                finding: "019-statrs-beta-cdf",
                points: expected::NBINOM_CDF,
            }],
        }
        .run(|p| {
            let k = count(p.scalar("k"));
            Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).cdf(k))
        }),
        Check {
            function: "statrs::distribution::NegativeBinomial::sf",
            dataset: "nbinom_sf",
            expected: &[
                Expected {
                    finding: "019-statrs-beta-cdf",
                    points: expected::NBINOM_SF,
                },
                Expected {
                    finding: "070-statrs-negative-binomial",
                    points: expected::NBINOM_SF_ROUNDED,
                },
            ],
        }
        .run(|p| {
            let k = count(p.scalar("k"));
            Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).sf(k))
        }),
        Check {
            function: "statrs::distribution::NegativeBinomial::inverse_cdf",
            dataset: "nbinom_ppf",
            expected: &[
                Expected {
                    finding: "066-statrs-poisson-inverse-cdf",
                    points: expected::NBINOM_PPF,
                },
                Expected {
                    finding: "069-statrs-discrete-inverse-cdf-at-one",
                    points: expected::NBINOM_PPF_AT_ONE,
                },
            ],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            let q = p.scalar("q");
            Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).inverse_cdf(q) as f64)
        }),
        Check {
            function: "statrs::distribution::Hypergeometric::pmf",
            dataset: "hypergeom_pmf",
            expected: &[Expected {
                finding: "052-statrs-hypergeometric",
                points: expected::HYPERGEOM_PMF,
            }],
        }
        .run(|p| Outcome::scalar(hypergeometric(p).pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Hypergeometric::ln_pmf",
            dataset: "hypergeom_logpmf",
            expected: &[
                Expected {
                    finding: "052-statrs-hypergeometric",
                    points: expected::HYPERGEOM_LOGPMF,
                },
                Expected {
                    finding: "071-statrs-hypergeometric-ln-pmf",
                    points: expected::HYPERGEOM_LOGPMF_PANIC,
                },
            ],
        }
        .run(|p| Outcome::scalar(hypergeometric(p).ln_pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Hypergeometric::cdf",
            dataset: "hypergeom_cdf",
            expected: &[Expected {
                finding: "052-statrs-hypergeometric",
                points: expected::HYPERGEOM_CDF,
            }],
        }
        .run(|p| Outcome::scalar(hypergeometric(p).cdf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Hypergeometric::sf",
            dataset: "hypergeom_sf",
            expected: &[Expected {
                finding: "052-statrs-hypergeometric",
                points: expected::HYPERGEOM_SF,
            }],
        }
        .run(|p| Outcome::scalar(hypergeometric(p).sf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Hypergeometric::inverse_cdf",
            dataset: "hypergeom_ppf",
            expected: &[
                Expected {
                    finding: "052-statrs-hypergeometric",
                    points: expected::HYPERGEOM_PPF,
                },
                Expected {
                    finding: "066-statrs-poisson-inverse-cdf",
                    points: expected::HYPERGEOM_PPF_SEARCH,
                },
            ],
        }
        // No time limit: the search cannot run forever (it doubles until the
        // end of the support, where `cdf` is exactly 1, then bisects whole
        // numbers), but it sums the cdf term by term, about 0.5 s per call in
        // a debug build at N = 1e9, n = 1e4.
        .run(|p| Outcome::scalar(hypergeometric(p).inverse_cdf(p.scalar("q")) as f64)),
        Check {
            function: "statrs::distribution::DiscreteUniform::pmf",
            dataset: "randint_pmf",
            expected: &[Expected {
                finding: "072-statrs-discrete-uniform",
                points: expected::RANDINT_PMF,
            }],
        }
        .run(|p| Outcome::scalar(discrete_uniform(p).pmf(whole(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::DiscreteUniform::ln_pmf",
            dataset: "randint_logpmf",
            expected: &[Expected {
                finding: "072-statrs-discrete-uniform",
                points: expected::RANDINT_LOGPMF,
            }],
        }
        .run(|p| Outcome::scalar(discrete_uniform(p).ln_pmf(whole(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::DiscreteUniform::cdf",
            dataset: "randint_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(discrete_uniform(p).cdf(whole(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::DiscreteUniform::sf",
            dataset: "randint_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(discrete_uniform(p).sf(whole(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::DiscreteUniform::inverse_cdf",
            dataset: "randint_ppf",
            expected: &[
                Expected {
                    finding: "072-statrs-discrete-uniform",
                    points: expected::RANDINT_PPF,
                },
                Expected {
                    finding: "066-statrs-poisson-inverse-cdf",
                    points: expected::RANDINT_PPF_SEARCH,
                },
            ],
        }
        // No time limit: in a debug build (the tests') the search's overflows
        // panic at once; only a release build loops forever (finding 066).
        .run(|p| Outcome::scalar(discrete_uniform(p).inverse_cdf(p.scalar("q")) as f64)),
        Check {
            function: "statrs::distribution::Bernoulli::pmf",
            dataset: "bernoulli_pmf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(bernoulli(p.scalar("p")).pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Bernoulli::ln_pmf",
            dataset: "bernoulli_logpmf",
            expected: &[Expected {
                finding: "067-statrs-binomial",
                points: expected::BERNOULLI_LOGPMF,
            }],
        }
        .run(|p| Outcome::scalar(bernoulli(p.scalar("p")).ln_pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Bernoulli::cdf",
            dataset: "bernoulli_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(bernoulli(p.scalar("p")).cdf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Bernoulli::sf",
            dataset: "bernoulli_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(bernoulli(p.scalar("p")).sf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Bernoulli::inverse_cdf",
            dataset: "bernoulli_ppf",
            expected: &[Expected {
                finding: "066-statrs-poisson-inverse-cdf",
                points: expected::BERNOULLI_PPF,
            }],
        }
        .run(|p| Outcome::scalar(bernoulli(p.scalar("p")).inverse_cdf(p.scalar("q")) as f64)),
        Check {
            function: "statrs::distribution::Triangular::cdf",
            dataset: "triang_cdf",
            expected: &[Expected {
                finding: "073-statrs-triangular-cdf",
                points: expected::TRIANG_CDF,
            }],
        }
        .run(|p| Outcome::scalar(triangular(p).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Triangular::sf",
            dataset: "triang_sf",
            expected: &[Expected {
                finding: "073-statrs-triangular-cdf",
                points: expected::TRIANG_SF,
            }],
        }
        .run(|p| Outcome::scalar(triangular(p).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Triangular::inverse_cdf",
            dataset: "triang_ppf",
            expected: &[Expected {
                finding: "074-statrs-triangular-inverse-cdf",
                points: expected::TRIANG_PPF,
            }],
        }
        .run(|p| Outcome::scalar(triangular(p).inverse_cdf(p.scalar("p")))),
        Check {
            function: "statrs::distribution::Uniform::cdf",
            dataset: "uniform_cdf",
            expected: &[Expected {
                finding: "075-statrs-uniform-cdf",
                points: expected::UNIFORM_CDF,
            }],
        }
        .run(|p| Outcome::scalar(uniform(p).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Uniform::sf",
            dataset: "uniform_sf",
            expected: &[Expected {
                finding: "075-statrs-uniform-cdf",
                points: expected::UNIFORM_SF,
            }],
        }
        .run(|p| Outcome::scalar(uniform(p).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Uniform::inverse_cdf",
            dataset: "uniform_ppf",
            expected: &[Expected {
                finding: "076-statrs-uniform-inverse-cdf",
                points: expected::UNIFORM_PPF,
            }],
        }
        .run(|p| Outcome::scalar(uniform(p).inverse_cdf(p.scalar("p")))),
        Check {
            function: "statrs::distribution::Categorical::pmf",
            dataset: "categorical_pmf",
            expected: &[Expected {
                finding: "077-statrs-categorical",
                points: expected::CATEGORICAL_PMF,
            }],
        }
        .run(|p| Outcome::scalar(categorical(p).pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Categorical::ln_pmf",
            dataset: "categorical_logpmf",
            expected: &[Expected {
                finding: "077-statrs-categorical",
                points: expected::CATEGORICAL_LOGPMF,
            }],
        }
        .run(|p| Outcome::scalar(categorical(p).ln_pmf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Categorical::cdf",
            dataset: "categorical_cdf",
            expected: &[Expected {
                finding: "077-statrs-categorical",
                points: expected::CATEGORICAL_CDF,
            }],
        }
        .run(|p| Outcome::scalar(categorical(p).cdf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Categorical::sf",
            dataset: "categorical_sf",
            expected: &[Expected {
                finding: "077-statrs-categorical",
                points: expected::CATEGORICAL_SF,
            }],
        }
        .run(|p| Outcome::scalar(categorical(p).sf(count(p.scalar("k"))))),
        Check {
            function: "statrs::distribution::Categorical::inverse_cdf",
            dataset: "categorical_ppf",
            expected: &[Expected {
                finding: "078-statrs-categorical-inverse-cdf",
                points: expected::CATEGORICAL_PPF,
            }],
        }
        .run(|p| Outcome::scalar(categorical(p).inverse_cdf(p.scalar("q")) as f64)),
        Check {
            function: "statrs::distribution::Multinomial::pmf",
            dataset: "multinomial_pmf",
            expected: &[Expected {
                finding: "081-statrs-multinomial",
                points: expected::MULTINOMIAL_PMF,
            }],
        }
        .run(|p| Outcome::scalar(multinomial(p, false))),
        Check {
            function: "statrs::distribution::Multinomial::ln_pmf",
            dataset: "multinomial_logpmf",
            expected: &[Expected {
                finding: "081-statrs-multinomial",
                points: expected::MULTINOMIAL_LOGPMF,
            }],
        }
        .run(|p| Outcome::scalar(multinomial(p, true))),
        Check {
            function: "statrs::distribution::Dirac::cdf",
            dataset: "dirac_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(dirac(p.scalar("v")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Dirac::sf",
            dataset: "dirac_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(dirac(p.scalar("v")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Empirical::cdf",
            dataset: "empirical_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(empirical(p).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Empirical::sf",
            dataset: "empirical_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(empirical(p).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::LogNormal::cdf",
            dataset: "lognorm_cdf",
            expected: &[Expected {
                finding: "039-statrs-log-normal",
                points: expected::LOGNORMAL_CDF,
            }],
        }
        .run(|p| Outcome::scalar(lognormal(p.scalar("mu"), p.scalar("sigma")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::LogNormal::sf",
            dataset: "lognorm_sf",
            expected: &[Expected {
                finding: "039-statrs-log-normal",
                points: expected::LOGNORMAL_SF,
            }],
        }
        .run(|p| Outcome::scalar(lognormal(p.scalar("mu"), p.scalar("sigma")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::LogNormal::inverse_cdf",
            dataset: "lognorm_ppf",
            expected: &[],
        }
        .run(|p| {
            Outcome::scalar(lognormal(p.scalar("mu"), p.scalar("sigma")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Exp::cdf",
            dataset: "expon_cdf",
            expected: &[Expected {
                finding: "023-statrs-exp-cdf",
                points: expected::EXP_CDF,
            }],
        }
        .run(|p| Outcome::scalar(exponential().cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Exp::sf",
            dataset: "expon_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(exponential().sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Exp::inverse_cdf",
            dataset: "expon_ppf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(exponential().inverse_cdf(p.scalar("p")))),
        // `Erlang` calls `Gamma` for `cdf`, `sf` and `inverse_cdf`, so these
        // three run on the gamma datasets' whole-number shapes and fail
        // exactly where `Gamma` does.
        Check {
            function: "statrs::distribution::Erlang::cdf",
            dataset: "gamma_cdf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::GAMMA_CDF,
            }],
        }
        .run_on(integer_shapes("gamma_cdf"), |p| {
            Outcome::scalar(erlang(p.scalar("a")).cdf(p.scalar("x")))
        }),
        Check {
            function: "statrs::distribution::Erlang::sf",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "012-statrs-gamma-cdf",
                points: expected::GAMMA_SF,
            }],
        }
        .run_on(integer_shapes("gamma_sf"), |p| {
            Outcome::scalar(erlang(p.scalar("a")).sf(p.scalar("x")))
        }),
        // Time-limited like `Gamma::inverse_cdf`, which it calls.
        Check {
            function: "statrs::distribution::Erlang::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[Expected {
                finding: "013-statrs-gamma-inverse-cdf",
                points: expected::GAMMA_PPF_WHOLE,
            }],
        }
        .run_on_with_time_limit(integer_shapes("gamma_ppf"), TIME_LIMIT, |p| {
            Outcome::scalar(erlang(p.scalar("a")).inverse_cdf(p.scalar("p")))
        }),
        Check {
            function: "statrs::distribution::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[Expected {
                finding: "019-statrs-beta-cdf",
                points: expected::BETA_CDF,
            }],
        }
        .run(|p| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).cdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Beta::sf",
            dataset: "beta_sf",
            expected: &[Expected {
                finding: "019-statrs-beta-cdf",
                points: expected::BETA_SF,
            }],
        }
        .run(|p| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).sf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::FisherSnedecor::cdf",
            dataset: "f_cdf",
            expected: &[Expected {
                finding: "021-statrs-fisher-snedecor-cdf",
                points: expected::F_CDF,
            }],
        }
        .run(|p| f_dist(p, "x", FisherSnedecor::cdf)),
        Check {
            function: "statrs::distribution::FisherSnedecor::sf",
            dataset: "f_sf",
            expected: &[Expected {
                finding: "021-statrs-fisher-snedecor-cdf",
                points: expected::F_SF,
            }],
        }
        .run(|p| f_dist(p, "x", FisherSnedecor::sf)),
        Check {
            function: "statrs::statistics::OnlineMoments::<3>::skewness",
            dataset: "skew",
            expected: &[
                Expected {
                    finding: "102-statrs-online-skewness",
                    points: expected::SKEW_SIZE,
                },
                Expected {
                    finding: "102-statrs-online-skewness",
                    points: expected::SKEW_CONSTANT,
                },
            ],
        }
        .run(online_skewness),
        Check {
            function: "statrs::statistics::OnlineMoments::<3>::skewness",
            dataset: "skew_offset",
            expected: &[Expected {
                finding: "102-statrs-online-skewness",
                points: expected::SKEW_OFFSET,
            }],
        }
        .run(online_skewness),
        Check {
            function: "statrs::density::kde::kde_pdf",
            dataset: "gaussian_kde",
            expected: &[Expected {
                finding: "241-statrs-kde-bandwidth",
                points: expected::KDE,
            }],
        }
        .run_on(at_bandwidth("gaussian_kde", neighbour_1d), density_1d),
        Check {
            function: "statrs::density::kde::kde_pdf (two dimensions)",
            dataset: "gaussian_kde_2d",
            expected: &[Expected {
                finding: "241-statrs-kde-bandwidth",
                points: expected::KDE_2D,
            }],
        }
        .run_on(at_bandwidth("gaussian_kde_2d", neighbour_2d), density_2d),
        Check {
            function: "statrs::density::knn::knn_pdf",
            dataset: "knn_density",
            expected: &[Expected {
                finding: "241-statrs-kde-bandwidth",
                points: expected::KNN,
            }],
        }
        .run(density_from_neighbours),
        Check {
            function: "statrs::distribution::Weibull::pdf",
            dataset: "weibull_pdf",
            expected: &[Expected {
                finding: "290-statrs-weibull-pdf",
                points: expected::WEIBULL_PDF,
            }],
        }
        .run(|p| Outcome::scalar(weibull(p.scalar("k"), p.scalar("lambda")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Weibull::ln_pdf",
            dataset: "weibull_logpdf",
            expected: &[Expected {
                finding: "290-statrs-weibull-pdf",
                points: expected::WEIBULL_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(weibull(p.scalar("k"), p.scalar("lambda")).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Pareto::pdf",
            dataset: "pareto_pdf",
            expected: &[Expected {
                finding: "291-statrs-pareto-pdf",
                points: expected::PARETO_PDF,
            }],
        }
        .run(|p| Outcome::scalar(pareto(p.scalar("alpha"), p.scalar("xm")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Pareto::ln_pdf",
            dataset: "pareto_logpdf",
            expected: &[Expected {
                finding: "291-statrs-pareto-pdf",
                points: expected::PARETO_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(pareto(p.scalar("alpha"), p.scalar("xm")).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Gumbel::pdf",
            dataset: "gumbel_pdf",
            expected: &[Expected {
                finding: "292-statrs-gumbel-ln-pdf",
                points: expected::GUMBEL_PDF,
            }],
        }
        .run(|p| Outcome::scalar(gumbel(p.scalar("mu"), p.scalar("beta")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Gumbel::ln_pdf",
            dataset: "gumbel_logpdf",
            expected: &[Expected {
                finding: "292-statrs-gumbel-ln-pdf",
                points: expected::GUMBEL_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(gumbel(p.scalar("mu"), p.scalar("beta")).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Laplace::pdf",
            dataset: "laplace_pdf",
            expected: &[Expected {
                finding: "293-statrs-laplace-ln-pdf",
                points: expected::LAPLACE_PDF,
            }],
        }
        .run(|p| Outcome::scalar(laplace(p.scalar("mu"), p.scalar("b")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Laplace::ln_pdf",
            dataset: "laplace_logpdf",
            expected: &[Expected {
                finding: "293-statrs-laplace-ln-pdf",
                points: expected::LAPLACE_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(laplace(p.scalar("mu"), p.scalar("b")).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Cauchy::pdf",
            dataset: "cauchy_pdf",
            expected: &[Expected {
                finding: "294-statrs-cauchy-pdf",
                points: expected::CAUCHY_PDF,
            }],
        }
        .run(|p| Outcome::scalar(cauchy(p.scalar("mu"), p.scalar("b")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Cauchy::ln_pdf",
            dataset: "cauchy_logpdf",
            expected: &[Expected {
                finding: "294-statrs-cauchy-pdf",
                points: expected::CAUCHY_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(cauchy(p.scalar("mu"), p.scalar("b")).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Levy::pdf",
            dataset: "levy_pdf",
            expected: &[Expected {
                finding: "295-statrs-levy-pdf",
                points: expected::LEVY_PDF,
            }],
        }
        .run(|p| Outcome::scalar(levy(p.scalar("mu"), p.scalar("c")).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Levy::ln_pdf",
            dataset: "levy_logpdf",
            expected: &[Expected {
                finding: "295-statrs-levy-pdf",
                points: expected::LEVY_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(levy(p.scalar("mu"), p.scalar("c")).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Triangular::pdf",
            dataset: "triang_pdf",
            expected: &[Expected {
                finding: "296-statrs-triangular-pdf",
                points: expected::TRIANG_PDF,
            }],
        }
        .run(|p| Outcome::scalar(triangular(p).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Triangular::ln_pdf",
            dataset: "triang_logpdf",
            expected: &[Expected {
                finding: "296-statrs-triangular-pdf",
                points: expected::TRIANG_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(triangular(p).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Uniform::pdf",
            dataset: "uniform_pdf",
            expected: &[Expected {
                finding: "301-statrs-uniform-pdf",
                points: expected::UNIFORM_PDF,
            }],
        }
        .run(|p| Outcome::scalar(uniform(p).pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Uniform::ln_pdf",
            dataset: "uniform_logpdf",
            expected: &[Expected {
                finding: "301-statrs-uniform-pdf",
                points: expected::UNIFORM_LOGPDF,
            }],
        }
        .run(|p| Outcome::scalar(uniform(p).ln_pdf(p.scalar("x")))),
        Check {
            function: "statrs::distribution::Dirichlet::variance",
            dataset: "dirichlet_cov",
            expected: &[Expected {
                finding: "297-statrs-dirichlet-variance",
                points: expected::DIRICHLET_COV,
            }],
        }
        .run(dirichlet_covariance),
        Check {
            function: "statrs::distribution::Hypergeometric::mode",
            dataset: "hypergeom_mode",
            expected: &[Expected {
                finding: "298-statrs-hypergeometric-mode",
                points: expected::HYPERGEOM_MODE,
            }],
        }
        .run(hypergeometric_mode),
        Check {
            function: "statrs::distribution::DiscreteUniform::mean (and variance, mode)",
            dataset: "randint_stats",
            expected: &[Expected {
                finding: "299-statrs-discrete-uniform-moments",
                points: expected::RANDINT_STATS,
            }],
        }
        .run(discrete_uniform_moments),
        Check {
            function: "statrs::distribution::NegativeBinomial::cdf (and pmf, sf, inverse_cdf) at r = 0",
            dataset: "nbinom_zero",
            expected: &[Expected {
                finding: "300-statrs-negative-binomial-zero",
                points: expected::NBINOM_ZERO,
            }],
        }
        .run(no_successes),
        Check {
            function: "statrs::statistics::OrderStatistics::ranks",
            dataset: "rankdata",
            expected: &[
                Expected {
                    finding: "089-statrs-ranks",
                    points: expected::RANKDATA_INFINITY,
                },
                Expected {
                    finding: "089-statrs-ranks",
                    points: expected::RANKDATA_NAN,
                },
            ],
        }
        .run(ranks),
        Check {
            function: "statrs::statistics::Statistics::geometric_mean",
            dataset: "gmean",
            expected: &[Expected {
                finding: "118-statrs-geometric-mean",
                points: expected::GMEAN,
            }],
        }
        .run(geometric_mean),
        Check {
            function: "statrs::statistics::Statistics::geometric_mean",
            dataset: "gmean_wide",
            expected: &[Expected {
                finding: "118-statrs-geometric-mean",
                points: expected::GMEAN_WIDE,
            }],
        }
        .run(geometric_mean),
        Check {
            function: "statrs::statistics::Statistics::harmonic_mean",
            dataset: "hmean",
            expected: &[Expected {
                finding: "286-statrs-harmonic-mean",
                points: expected::HMEAN,
            }],
        }
        .run(harmonic_mean),
        Check {
            function: "statrs::stats_tests::ttest_onesample::ttest_onesample",
            dataset: "ttest_1samp",
            expected: &[Expected {
                finding: "026-statrs-ttest-onesample",
                points: expected::TTEST_1SAMP,
            }],
        }
        .run(|p| {
            statistic_and_pvalue(ttest_onesample(
                p.inputs["x"].clone(),
                p.scalar("mu"),
                alternative(p.scalar("alternative")),
                NaNPolicy::Error,
            ))
        }),
        Check {
            function: "statrs::stats_tests::chisquare::chisquare",
            dataset: "chisquare",
            expected: &[Expected {
                finding: "027-statrs-chisquare",
                points: expected::CHISQUARE,
            }],
        }
        .run(|p| {
            statistic_and_pvalue(chisquare(
                &counts(p),
                Some(&p.inputs["f_exp"]),
                Some(ddof(p)),
            ))
        }),
        // The same function with its default, equal expected frequencies.
        Check {
            function: "statrs::stats_tests::chisquare::chisquare",
            dataset: "chisquare",
            expected: &[Expected {
                finding: "027-statrs-chisquare",
                points: expected::CHISQUARE_EQUAL,
            }],
        }
        .run_on(equal_expected(), |p| {
            statistic_and_pvalue(chisquare(&counts(p), None, Some(ddof(p))))
        }),
        Check {
            function: "statrs::stats_tests::f_oneway::f_oneway",
            dataset: "f_oneway",
            expected: &[Expected {
                finding: "028-statrs-f-oneway",
                points: expected::F_ONEWAY,
            }],
        }
        .run(|p| statistic_and_pvalue(f_oneway(groups(p), NaNPolicy::Error))),
        Check {
            function: "statrs::stats_tests::skewtest::skewtest",
            dataset: "skewtest",
            expected: &[
                Expected {
                    finding: "029-statrs-skewtest",
                    points: expected::SKEWTEST,
                },
                Expected {
                    finding: "009-statrs-normal",
                    points: expected::SKEWTEST_ERFC,
                },
            ],
        }
        .run(|p| {
            statistic_and_pvalue(skewtest(
                p.inputs["x"].clone(),
                alternative(p.scalar("alternative")),
                NaNPolicy::Error,
            ))
        }),
        Check {
            function: "statrs::stats_tests::mannwhitneyu::mannwhitneyu",
            dataset: "mannwhitneyu",
            expected: &[
                Expected {
                    finding: "050-statrs-mannwhitneyu",
                    points: expected::MANNWHITNEYU,
                },
                Expected {
                    finding: "009-statrs-normal",
                    points: expected::MANNWHITNEYU_ERFC,
                },
            ],
        }
        .run(|p| {
            statistic_and_pvalue(mannwhitneyu(
                &p.inputs["x"],
                &p.inputs["y"],
                mwu_method(p.scalar("method")),
                alternative(p.scalar("alternative")),
            ))
        }),
        Check {
            function: "statrs::stats_tests::fisher::fishers_exact_with_odds_ratio",
            dataset: "fisher_exact",
            expected: &[
                Expected {
                    finding: "051-statrs-fishers-exact",
                    points: expected::FISHER_EXACT,
                },
                Expected {
                    finding: "052-statrs-hypergeometric",
                    points: expected::FISHER_EXACT_HYPERGEOMETRIC,
                },
            ],
        }
        .run(|p| {
            // The table entries are whole numbers (see the dataset grid), at most 2000.
            let table = ["a", "b", "c", "d"].map(|k| p.scalar(k) as u64);
            statistic_and_pvalue(fishers_exact_with_odds_ratio(
                &table,
                alternative(p.scalar("alternative")),
            ))
        }),
        Check {
            function: "statrs::stats_tests::ks_test::ks_onesample",
            dataset: "ks_1samp",
            expected: &[Expected {
                finding: "053-statrs-ks-onesample",
                points: expected::KS_1SAMP,
            }],
        }
        .run(|p| {
            let uniform = Uniform::new(0.0, 1.0).expect("valid parameters");
            statistic_and_pvalue(ks_onesample(
                p.inputs["x"].clone(),
                &uniform,
                ks_method(p.scalar("method")),
                NaNPolicy::Error,
            ))
        }),
        Check {
            function: "statrs::stats_tests::anderson_darling::anderson_darling",
            dataset: "anderson",
            expected: &[Expected {
                finding: "055-statrs-anderson-darling",
                points: expected::ANDERSON,
            }],
        }
        .run(|p| {
            let x = &p.inputs["x"];
            statistic_and_pvalue(if p.scalar("dist") == 0.0 {
                anderson_darling(x, &Uniform::new(0.0, 1.0).expect("valid parameters"))
            } else {
                anderson_darling(x, &exponential())
            })
        }),
    ]);
    // Before the time-limited tail, whose abandoned busy threads would slow
    // them down: the property checks (`properties.rs`).
    results.extend(properties::checks());
    results.extend([
        // Time-limited: the default discrete `inverse_cdf` doubles an upper
        // bound until the cdf reaches p and then bisects, so a cdf that never
        // reaches p could keep it searching.
        Check {
            function: "statrs::distribution::Poisson::inverse_cdf",
            dataset: "poisson_ppf",
            expected: &[
                Expected {
                    finding: "066-statrs-poisson-inverse-cdf",
                    points: expected::POISSON_PPF,
                },
                Expected {
                    finding: "069-statrs-discrete-inverse-cdf-at-one",
                    points: expected::POISSON_PPF_AT_ONE,
                },
            ],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(poisson(p.scalar("lambda")).inverse_cdf(p.scalar("p")) as f64)
        }),
        // Near the end: it loops forever at 7 points (finding 020); the
        // abandoned threads only share the CPU with `t_ppf`, whose correct
        // points need microseconds.
        Check {
            function: "statrs::distribution::Beta::inverse_cdf",
            dataset: "betaincinv",
            expected: &[Expected {
                finding: "020-statrs-beta-inverse-cdf",
                points: expected::BETA_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).inverse_cdf(p.scalar("p")))
        }),
        // It calls `inv_beta_reg` like `Beta::inverse_cdf`, so it can loop
        // forever too.
        Check {
            function: "statrs::distribution::FisherSnedecor::inverse_cdf",
            dataset: "f_ppf",
            expected: &[Expected {
                finding: "022-statrs-fisher-snedecor-inverse-cdf",
                points: expected::F_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| f_dist(p, "p", FisherSnedecor::inverse_cdf)),
        // Near the end: it loops forever at every 0 < p < 1 for v = -inf
        // (finding 079), and the abandoned threads keep a CPU busy.
        Check {
            function: "statrs::distribution::Dirac::inverse_cdf",
            dataset: "dirac_ppf",
            expected: &[Expected {
                finding: "079-statrs-dirac-inverse-cdf",
                points: expected::DIRAC_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(dirac(p.scalar("v")).inverse_cdf(p.scalar("p")))
        }),
        // Last: it loops forever at some points (finding 011), and the
        // abandoned threads keep a CPU busy until the test ends.
        Check {
            function: "statrs::distribution::StudentsT::inverse_cdf",
            dataset: "t_ppf",
            expected: &[Expected {
                finding: "011-statrs-students-t-inverse-cdf",
                points: expected::T_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            Outcome::scalar(students_t(p.scalar("df")).inverse_cdf(p.scalar("p")))
        }),
        // Two calls of the same function.
        Check {
            function: "statrs::distribution::StudentsT::inverse_cdf (interval)",
            dataset: "t_interval",
            expected: &[Expected {
                finding: "011-statrs-students-t-inverse-cdf",
                points: expected::T_INTERVAL,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, |p| {
            let [c, df, loc, scale] = ["confidence", "df", "loc", "scale"].map(|k| p.scalar(k));
            let d = StudentsT::new(loc, scale, df).expect("valid parameters");
            let limits = [(1.0 - c) / 2.0, (1.0 + c) / 2.0].map(|q| vec![d.inverse_cdf(q)]);
            Outcome::Value(limits.to_vec())
        }),
        Check {
            function: "statrs::distribution::ContinuousCDF::try_inverse_cdf (the default)",
            dataset: "rv_continuous_ppf",
            expected: &[Expected {
                finding: "117-statrs-continuous-inverse-cdf",
                points: expected::RV_CONTINUOUS_PPF,
            }],
        }
        .run_with_time_limit(TIME_LIMIT, user_quantile),
    ]);
    finish("statrs", &results);
}
