//! The fix in `fixes/statrs/` (`statrs_fix`) on the same data as the statrs
//! originals it replaces.

use harness::{Check, Dataset, Expected, Outcome, finish, workspace_root};
use nalgebra::{Cholesky, DMatrix, DVector, Dyn, SVector};
// statrs's `DiscreteCDF` for the statrs originals; the fix crate's own
// `DiscreteCDF` (whose default `inverse_cdf` patch 0005 replaces) for its
// discrete distributions.
use statrs::density::DensityError;
use statrs::distribution::{Continuous as _, ContinuousCDF, Discrete as _, DiscreteCDF as _};
use statrs::statistics::{Distribution as _, Mode as _, VarianceN as _};
// The same holds for `ContinuousCDF` since part 126, for the distributions that it copies.
use statrs_fix::density::{kde::kde_pdf, knn::knn_pdf};
use statrs_fix::distribution::{
    Bernoulli, Beta, Binomial, Categorical, Cauchy, Chi, ChiSquared, ContinuousCDF as FixedCDF,
    Dirac, Dirichlet, DiscreteCDF, DiscreteUniform, Empirical, Erlang, Exp, FisherSnedecor, Gamma,
    Geometric, Gumbel, Hypergeometric, InverseCdfError, InverseGamma, Laplace, Levy, LogNormal,
    Multinomial, MultivariateNormal, MultivariateStudent, NegativeBinomial, Normal, Pareto,
    Poisson, StudentsT, Triangular, Uniform, Weibull, normal,
};
use statrs_fix::function::{beta, erf, factorial, gamma, logistic};
use statrs_fix::statistics::{
    Accumulate as _, Data, OnlineSkewness, OrderStatistics as _, RankTieBreaker, Statistics as _,
};
use statrs_fix::stats_tests::anderson_darling::anderson_darling;
use statrs_fix::stats_tests::chisquare::chisquare;
use statrs_fix::stats_tests::f_oneway::f_oneway;
use statrs_fix::stats_tests::fisher::{fishers_exact, fishers_exact_with_odds_ratio};
use statrs_fix::stats_tests::ks_test::{
    KSOneSampleAlternativeMethod, KSTwoSampleAlternativeMethod, ks_onesample, ks_twosample,
};
use statrs_fix::stats_tests::mannwhitneyu::mannwhitneyu;
use statrs_fix::stats_tests::skewtest::skewtest;
use statrs_fix::stats_tests::ttest_onesample::ttest_onesample;

use crate::expected;
use crate::watchdog::Watchdog;

use statrs::stats_tests::mannwhitneyu::MannWhitneyUMethod;
use statrs::stats_tests::{Alternative, NaNPolicy};

/// The log-normal distribution with location `mu` and scale `sigma`.
fn lognormal(mu: f64, sigma: f64) -> LogNormal {
    LogNormal::new(mu, sigma).expect("valid parameters")
}

// The helpers below are copies of those in `crates/check-statrs/src/verify.rs`.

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

/// The gamma distribution with shape `a` and rate 1 (the reference data's
/// parametrisation).
fn gamma_dist(a: f64) -> Gamma {
    Gamma::new(a, 1.0).expect("valid parameters")
}

/// Chi-squared with `df = 2a` degrees of freedom, checked on the gamma
/// datasets at 2x (doubling is exact on these grids).
fn chi_squared(a: f64) -> ChiSquared {
    ChiSquared::new(2.0 * a).expect("valid parameters")
}

/// The Erlang distribution with shape `a` (a whole number) and rate 1.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "`a` is a whole number from 1 to 1e15 (`integer_shapes`)"
)]
fn erlang(a: f64) -> Erlang {
    Erlang::new(a as u64, 1.0).expect("valid parameters")
}

/// The inverse gamma distribution with shape `a` and rate 1.
fn inverse_gamma(a: f64) -> InverseGamma {
    InverseGamma::new(a, 1.0).expect("valid parameters")
}

/// The chi distribution with `k` degrees of freedom (an integer in the data).
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "`k` is a whole number from 1 to 1e15 in the data"
)]
fn chi(k: f64) -> Chi {
    assert!(
        k.fract() == 0.0 && k >= 1.0,
        "chi data has a non-integer k: {k}"
    );
    Chi::new(k as u64).expect("valid parameters")
}

/// The exponential distribution with rate 1 (the reference data's parametrisation).
fn exponential() -> Exp {
    Exp::new(1.0).expect("valid parameters")
}

/// The point's Weibull distribution, shape first.
fn weibull(p: &harness::Point) -> Weibull {
    Weibull::new(p.scalar("k"), p.scalar("lambda")).expect("valid parameters")
}

/// The point's Pareto distribution, scale first.
fn pareto(p: &harness::Point) -> Pareto {
    Pareto::new(p.scalar("xm"), p.scalar("alpha")).expect("valid parameters")
}

/// The point's Gumbel distribution.
fn gumbel(p: &harness::Point) -> Gumbel {
    Gumbel::new(p.scalar("mu"), p.scalar("beta")).expect("valid parameters")
}

/// The point's Laplace distribution.
fn laplace(p: &harness::Point) -> Laplace {
    Laplace::new(p.scalar("mu"), p.scalar("b")).expect("valid parameters")
}

/// The point's Cauchy distribution.
fn cauchy(p: &harness::Point) -> Cauchy {
    Cauchy::new(p.scalar("mu"), p.scalar("b")).expect("valid parameters")
}

/// The point's Levy distribution.
fn levy(p: &harness::Point) -> Levy {
    Levy::new(p.scalar("mu"), p.scalar("c")).expect("valid parameters")
}

/// The point's triangular distribution on `[a, b]` with the mode `c`.
fn triangular(p: &harness::Point) -> Triangular {
    Triangular::new(p.scalar("a"), p.scalar("b"), p.scalar("c")).expect("valid parameters")
}

/// The point's uniform distribution on `[a, b]`.
fn uniform(p: &harness::Point) -> Uniform {
    Uniform::new(p.scalar("a"), p.scalar("b")).expect("valid parameters")
}

/// All probability at `v`.
fn dirac(v: f64) -> Dirac {
    Dirac::new(v).expect("valid parameters")
}

/// A distribution of the user's own, with only its cdf and sf; its quantile is the patched
/// trait's default.
struct User(integrands::UserDistribution);

impl statrs::statistics::Min<f64> for User {
    fn min(&self) -> f64 {
        self.0.support().0
    }
}

impl statrs::statistics::Max<f64> for User {
    fn max(&self) -> f64 {
        self.0.support().1
    }
}

impl FixedCDF<f64, f64> for User {
    fn cdf(&self, x: f64) -> f64 {
        self.0.cdf(x)
    }

    fn sf(&self, x: f64) -> f64 {
        self.0.sf(x)
    }
}

/// `scipy.stats.rv_continuous.ppf(p, scale=scale)`: `try_inverse_cdf`, which can refuse a p
/// outside [0, 1].
fn user_quantile(p: &harness::Point) -> Outcome {
    let d = User(integrands::UserDistribution::new(
        p.scalar("kind"),
        p.scalar("scale"),
    ));
    match d.try_inverse_cdf(p.scalar("p")) {
        Ok(x) => Outcome::scalar(x),
        Err(e) => Outcome::Error(format!("{e:?}")),
    }
}

/// The Poisson distribution with rate `lambda`.
fn poisson(lambda: f64) -> Poisson {
    Poisson::new(lambda).expect("valid parameters")
}

/// A count `k` of the data as statrs's `u64`. The data holds whole numbers up
/// to 1e18, all exact as doubles and below `u64::MAX`.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "checked: a whole number from 0 to 1e18"
)]
fn count(k: f64) -> u64 {
    assert!(
        k.fract() == 0.0 && (0.0..=1e18).contains(&k),
        "count data has a value that is not a whole number up to 1e18: {k}"
    );
    k as u64
}

/// Student's t with `df` degrees of freedom (the reference data has location
/// 0, scale 1).
fn students_t(df: f64) -> StudentsT {
    StudentsT::new(0.0, 1.0, df).expect("valid parameters")
}

/// The raw moment E[X^n], n = 1, 2 or 3, of the point's Student's t distribution, from its mean
/// and skewness and `sd`, its standard deviation; `Error` where one of them does not exist.
fn t_moment(p: &harness::Point, sd: impl Fn(&StudentsT) -> Option<f64>) -> Outcome {
    let (loc, scale) = (p.scalar("loc"), p.scalar("scale"));
    let d = StudentsT::new(loc, scale, p.scalar("df")).expect("valid parameters");
    let moment = || {
        let mean = d.mean()?;
        if p.scalar("order") < 1.5 {
            return Some(mean);
        }
        let sd = sd(&d)?;
        if p.scalar("order") < 2.5 {
            return Some(mean * mean + sd * sd);
        }
        Some(mean * (mean * mean + 3.0 * sd * sd) + d.skewness()? * sd * sd * sd)
    };
    moment().map_or_else(|| Outcome::Error("None".into()), Outcome::scalar)
}

/// `x`, the mean and the covariance matrix of a multivariate normal point: `repeats` independent
/// copies of its block.
fn mvn_inputs(p: &harness::Point) -> (DVector<f64>, DVector<f64>, DMatrix<f64>) {
    block_inputs(p, "mean", "cov")
}

/// `x` and the inputs called `center` and `matrix` of a multivariate point: `repeats` independent
/// copies of its block.
fn block_inputs(
    p: &harness::Point,
    center: &str,
    matrix: &str,
) -> (DVector<f64>, DVector<f64>, DMatrix<f64>) {
    let repeats = usize::try_from(count(p.scalar("repeats"))).expect("at most 400");
    let block = p.inputs["x"].len();
    let whole = |name: &str| DVector::from_vec(p.inputs[name].repeat(repeats));
    let cov = DMatrix::from_fn(block * repeats, block * repeats, |i, j| {
        if i / block == j / block {
            p.inputs[matrix][i % block * block + j % block]
        } else {
            0.0
        }
    });
    (whole("x"), whole(center), cov)
}

/// The accumulator over the values `x`.
fn online(x: &[f64]) -> OnlineSkewness {
    x.iter()
        .copied()
        .fold(OnlineSkewness::default(), OnlineSkewness::push)
}

/// The skewness of the point's sample, `Error` where it is `None`.
fn skewness(p: &harness::Point) -> Outcome {
    online(&p.inputs["x"])
        .skewness()
        .map_or_else(|| Outcome::Error("None".into()), Outcome::scalar)
}

/// The one-sample t-test of the point from the accumulator's mean and variance: neither has a
/// dataset of its own.
fn ttest_from_moments(p: &harness::Point) -> Outcome {
    let x = &p.inputs["x"];
    let moments = online(x);
    let (mean, variance) = (moments.mean(), moments.variance());
    let n = x.iter().fold(0.0, |n, _| n + 1.0);
    let t = (mean.expect("n >= 2") - p.scalar("mu")) / (variance.expect("n >= 2") / n).sqrt();
    let d = students_t(n - 1.0);
    let pvalue = match alternative(p.scalar("alternative")) {
        Alternative::Less => d.cdf(t),
        Alternative::TwoSided => 2.0 * d.sf(t.abs()),
        Alternative::Greater => d.sf(t),
    };
    Outcome::Value(vec![vec![t], vec![pvalue]])
}

/// The geometric mean of the point's sample, repeated.
fn geometric_mean(p: &harness::Point) -> Outcome {
    let repeats = usize::try_from(count(p.scalar("repeats"))).expect("at most 1e6");
    Outcome::scalar(p.inputs["x"].repeat(repeats).geometric_mean())
}

/// The harmonic mean of the point's pattern repeated as often as it says.
fn harmonic_mean(p: &harness::Point) -> Outcome {
    let repeats = usize::try_from(count(p.scalar("repeats"))).expect("at most 1e6");
    Outcome::scalar(p.inputs["x"].repeat(repeats).harmonic_mean())
}

/// The variance of the multivariate t distribution in one dimension, for a `t_moment` point of
/// order 2 with location 0. The shape matrix holds the square of the scale.
fn mvt_variance(p: &harness::Point) -> Outcome {
    let scale = p.scalar("scale");
    let d = MultivariateStudent::new(vec![0.0], vec![scale * scale], p.scalar("df"));
    match d.expect("valid parameters").variance() {
        Some(v) => Outcome::scalar(v[(0, 0)]),
        None => Outcome::Error("None".to_string()),
    }
}

/// The beta distribution with shapes `a` and `b`.
fn beta_dist(a: f64, b: f64) -> Beta {
    Beta::new(a, b).expect("valid parameters")
}

/// The F distribution with `d1` and `d2` degrees of freedom.
fn fisher_snedecor(d1: f64, d2: f64) -> FisherSnedecor {
    FisherSnedecor::new(d1, d2).expect("valid parameters")
}

/// The binomial distribution with `n` trials (a count of the data) and
/// success probability `p`.
fn binomial(n: f64, p: f64) -> Binomial {
    Binomial::new(p, count(n)).expect("valid parameters")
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

/// The geometric distribution (trials up to the first success) with success
/// probability `p`.
fn geometric(p: f64) -> Geometric {
    Geometric::new(p).expect("valid parameters")
}

/// The categorical distribution on 0..n-1 with the point's (unnormalised)
/// weight vector `w`.
fn categorical(p: &harness::Point) -> Categorical {
    Categorical::new(&p.inputs["w"]).expect("valid parameters")
}

/// The multinomial distribution of `n` trials with the point's (unnormalised) weight vector `w`,
/// and the count vector `x`: whole numbers below 2^64, some above `count`'s 1e18.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "checked: a whole number below 2^64"
)]
fn multinomial(p: &harness::Point) -> (Multinomial<Dyn>, DVector<u64>) {
    let weights = DVector::from_vec(p.inputs["w"].clone());
    let dist =
        Multinomial::new_from_nalgebra(weights, count(p.scalar("n"))).expect("valid parameters");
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
    (dist, x.into())
}

/// The empirical distribution of the point's sample `s`, built with `add`.
fn empirical(p: &harness::Point) -> Empirical {
    let mut sample = Empirical::new().expect("never an error");
    for &x in &p.inputs["s"] {
        sample.add(x);
    }
    sample
}

/// What `try_inverse_cdf` returned: the quantile, or its error.
fn checked_quantile(k: Result<u64, InverseCdfError>) -> Outcome {
    match k {
        Ok(k) => Outcome::scalar(quantile(k)),
        Err(e) => Outcome::Error(format!("{e:?}")),
    }
}

/// The discrete uniform distribution on the whole numbers `a..=b` (both ends
/// of the data).
fn discrete_uniform(p: &harness::Point) -> DiscreteUniform {
    DiscreteUniform::new(whole(p.scalar("a")), whole(p.scalar("b"))).expect("valid parameters")
}

/// The Bernoulli distribution (one trial) with success probability `p`.
fn bernoulli(p: f64) -> Bernoulli {
    Bernoulli::new(p).expect("valid parameters")
}

/// A whole number of the data as statrs's `i64`. The data holds whole-number
/// doubles from -2^63 to 2^63 - 1024 (the largest double below 2^63), all
/// exact `i64` values.
#[expect(
    clippy::cast_possible_truncation,
    reason = "checked: a whole number in the i64 range"
)]
fn whole(x: f64) -> i64 {
    assert!(
        x.fract() == 0.0 && (-(2f64.powi(63))..2f64.powi(63)).contains(&x),
        "whole-number data has a value that is not an i64: {x}"
    );
    x as i64
}

/// A discrete quantile as a double for the report. The answers of the data
/// are whole numbers that doubles hold exactly or to their rounding, as in
/// `crates/check-statrs/src/verify.rs`.
#[expect(
    clippy::cast_precision_loss,
    reason = "the reference answers are doubles too"
)]
fn quantile<K: Into<i128>>(k: K) -> f64 {
    k.into() as f64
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

/// The points of a gamma dataset whose shape `a` is a whole number, the shapes
/// an Erlang distribution can have. The report counts only these points, and
/// its grid line says so.
fn integer_shapes(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{name}: {e}"));
    data.points.retain(|p| p.scalar("a").fract() == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the whole-number shapes of the {name} grid (a = 1, 2, 3, 5, 10, 20, 50, 100, 1e3, \
         1e4, 1e5, 1e6{}), {} of its points. The full grid: {}",
        if name == "gamma_pdf" {
            "; for the density also 143, 144, 150, 160, 161, 200, 1e8, 1e10, 1e15"
        } else {
            ""
        },
        data.points.len(),
        data.header.grid
    );
    data
}

/// The points of the gammaln dataset where Gamma(x) is positive or x is a pole,
/// as in `crates/check-statrs/src/verify.rs`: `ln_gamma` is documented as the
/// logarithm of Gamma, not of |Gamma|.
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

/// The points of the binom dataset with whole n and k from 0 to 1e18, as in
/// `crates/check-statrs/src/verify.rs`: `binomial` takes `u64` arguments.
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

/// The 2 x 2 table of a point; whole numbers, at most 2000.
fn table(p: &harness::Point) -> [u64; 4] {
    ["a", "b", "c", "d"].map(|k| count(p.scalar(k)))
}

/// The entry (i, j) of the covariance matrix.
fn dirichlet_covariance(p: &harness::Point) -> Outcome {
    let d = Dirichlet::new(p.inputs["alpha"].clone()).expect("valid parameters");
    let covariance = d.variance().expect("always given");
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
fn statrs_fix_matches_reference() {
    let dog = Watchdog::start("statrs_fix_matches_reference");
    let results = [
        Check {
            function: "statrs_fix::function::erf::erf",
            dataset: "erf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(erf::erf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::erf::erfc",
            dataset: "erfc",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(erf::erfc(p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::digamma",
            dataset: "digamma",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::digamma(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::normal::cdf_unchecked",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(normal::cdf_unchecked(p.scalar("x"), 0.0, 1.0)))),
        Check {
            function: "statrs_fix::distribution::normal::sf_unchecked",
            dataset: "norm_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(normal::sf_unchecked(p.scalar("x"), 0.0, 1.0)))),
        // `Normal::new(0, 1).cdf`.
        Check {
            function: "statrs_fix::distribution::Normal::new",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let n = Normal::new(0.0, 1.0).expect("valid parameters");
                Outcome::scalar(n.cdf(p.scalar("x")))
            })
        }),
        // `Normal::standard().sf`.
        Check {
            function: "statrs_fix::distribution::Normal::standard",
            dataset: "norm_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(Normal::standard().sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::LogNormal::cdf",
            dataset: "lognorm_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(lognormal(p.scalar("mu"), p.scalar("sigma")).cdf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::LogNormal::sf",
            dataset: "lognorm_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(lognormal(p.scalar("mu"), p.scalar("sigma")).sf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::ttest_onesample::ttest_onesample",
            dataset: "ttest_1samp",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(ttest_onesample(
                    p.inputs["x"].clone(),
                    p.scalar("mu"),
                    alternative(p.scalar("alternative")),
                    NaNPolicy::Error,
                ))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::chisquare::chisquare",
            dataset: "chisquare",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(chisquare(
                    &counts(p),
                    Some(&p.inputs["f_exp"]),
                    Some(ddof(p)),
                ))
            })
        }),
        // The same function with its default, equal expected frequencies.
        Check {
            function: "statrs_fix::stats_tests::chisquare::chisquare",
            dataset: "chisquare",
            expected: &[],
        }
        .run_on(equal_expected(), |p| {
            dog.time(|| statistic_and_pvalue(chisquare(&counts(p), None, Some(ddof(p)))))
        }),
        Check {
            function: "statrs_fix::stats_tests::skewtest::skewtest",
            dataset: "skewtest",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(skewtest(
                    p.inputs["x"].clone(),
                    alternative(p.scalar("alternative")),
                    NaNPolicy::Error,
                ))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::mannwhitneyu::mannwhitneyu",
            dataset: "mannwhitneyu",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(mannwhitneyu(
                    &p.inputs["x"],
                    &p.inputs["y"],
                    mwu_method(p.scalar("method")),
                    alternative(p.scalar("alternative")),
                ))
            })
        }),
        Check {
            function: "statrs_fix::function::gamma::gamma_lr",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::gamma_lr(p.scalar("a"), p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::gamma_lr",
            dataset: "gammainc_large",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::gamma_lr(p.scalar("a"), p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::checked_gamma_lr",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| {
            dog.time(
                || match gamma::checked_gamma_lr(p.scalar("a"), p.scalar("x")) {
                    Ok(v) => Outcome::scalar(v),
                    Err(e) => Outcome::Error(format!("{e:?}")),
                },
            )
        }),
        // Q(a, x) is the gamma distribution's sf with rate 1, the gamma_sf
        // data's parametrisation.
        Check {
            function: "statrs_fix::function::gamma::gamma_ur",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::gamma_ur(p.scalar("a"), p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::checked_gamma_ur",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(
                || match gamma::checked_gamma_ur(p.scalar("a"), p.scalar("x")) {
                    Ok(v) => Outcome::scalar(v),
                    Err(e) => Outcome::Error(format!("{e:?}")),
                },
            )
        }),
        Check {
            function: "statrs_fix::distribution::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma_dist(p.scalar("a")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Gamma::sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma_dist(p.scalar("a")).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::ChiSquared::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi_squared(p.scalar("a")).cdf(2.0 * p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::ChiSquared::sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi_squared(p.scalar("a")).sf(2.0 * p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Erlang::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run_on(integer_shapes("gamma_cdf"), |p| {
            dog.time(|| Outcome::scalar(erlang(p.scalar("a")).cdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::Erlang::sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run_on(integer_shapes("gamma_sf"), |p| {
            dog.time(|| Outcome::scalar(erlang(p.scalar("a")).sf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::InverseGamma::cdf",
            dataset: "invgamma_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(inverse_gamma(p.scalar("a")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::InverseGamma::sf",
            dataset: "invgamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(inverse_gamma(p.scalar("a")).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Chi::cdf",
            dataset: "chi_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi(p.scalar("k")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Chi::sf",
            dataset: "chi_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi(p.scalar("k")).sf(p.scalar("x"))))),
        // `freedom` has no data of its own: the degrees of freedom `sf` reads
        // must be the data's k.
        Check {
            function: "statrs_fix::distribution::Chi::freedom",
            dataset: "chi_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let c = chi(p.scalar("k"));
                assert_eq!(
                    f64::from(u32::try_from(c.freedom()).unwrap()).to_bits(),
                    p.scalar("k").to_bits()
                );
                Outcome::scalar(c.sf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Poisson::cdf",
            dataset: "poisson_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(poisson(p.scalar("lambda")).cdf(count(p.scalar("k")))))
        }),
        Check {
            function: "statrs_fix::distribution::Poisson::sf",
            dataset: "poisson_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(poisson(p.scalar("lambda")).sf(count(p.scalar("k")))))
        }),
        Check {
            function: "statrs_fix::function::beta::beta_reg",
            dataset: "betainc",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::function::beta::beta_reg",
            dataset: "betainc_large",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::function::beta::beta_reg",
            dataset: "betainc_switch",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::function::beta::checked_beta_reg",
            dataset: "betainc",
            expected: &[],
        }
        .run(|p| {
            dog.time(
                || match beta::checked_beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")) {
                    Ok(v) => Outcome::scalar(v),
                    Err(e) => Outcome::Error(format!("{e:?}")),
                },
            )
        }),
        Check {
            function: "statrs_fix::distribution::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).cdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::Beta::sf",
            dataset: "beta_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).sf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::StudentsT::cdf",
            dataset: "t_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(students_t(p.scalar("df")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::StudentsT::sf",
            dataset: "t_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(students_t(p.scalar("df")).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::FisherSnedecor::cdf",
            dataset: "f_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(fisher_snedecor(p.scalar("d1"), p.scalar("d2")).cdf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::FisherSnedecor::sf",
            dataset: "f_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(fisher_snedecor(p.scalar("d1"), p.scalar("d2")).sf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Binomial::cdf",
            dataset: "binom_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).cdf(count(p.scalar("k"))))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Binomial::sf",
            dataset: "binom_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).sf(count(p.scalar("k"))))
            })
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::cdf",
            dataset: "nbinom_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let k = count(p.scalar("k"));
                Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).cdf(k))
            })
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::sf",
            dataset: "nbinom_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let k = count(p.scalar("k"));
                Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).sf(k))
            })
        }),
        // Patch 0005: the gamma quantile solver of Milestone 5 part 59.
        Check {
            function: "statrs_fix::distribution::Gamma::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(gamma_dist(p.scalar("a")).inverse_cdf(p.scalar("p"))))
        }),
        Check {
            function: "statrs_fix::distribution::ChiSquared::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(chi_squared(p.scalar("a")).inverse_cdf(p.scalar("p")) / 2.0)
            })
        }),
        Check {
            function: "statrs_fix::distribution::Erlang::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run_on(integer_shapes("gamma_ppf"), |p| {
            dog.time(|| Outcome::scalar(erlang(p.scalar("a")).inverse_cdf(p.scalar("p"))))
        }),
        // Patch 0005: the default discrete `inverse_cdf`, on every statrs
        // distribution that uses it and that the data covers.
        Check {
            function: "statrs_fix::distribution::Poisson::inverse_cdf",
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
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(quantile(
                    poisson(p.scalar("lambda")).inverse_cdf(p.scalar("p")),
                ))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Binomial::inverse_cdf",
            dataset: "binom_ppf",
            expected: &[Expected {
                finding: "066-statrs-poisson-inverse-cdf",
                points: expected::BINOM_PPF,
            }],
        }
        .run(|p| {
            dog.time(|| {
                let q = p.scalar("q");
                Outcome::scalar(quantile(
                    binomial(p.scalar("n"), p.scalar("p")).inverse_cdf(q),
                ))
            })
        }),
        // `p` has no data of its own: the success probability must be the
        // data's p.
        Check {
            function: "statrs_fix::distribution::Binomial::p",
            dataset: "binom_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let b = binomial(p.scalar("n"), p.scalar("p"));
                assert_eq!(b.p().to_bits(), p.scalar("p").to_bits());
                Outcome::scalar(b.sf(count(p.scalar("k"))))
            })
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::inverse_cdf",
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
        .run(|p| {
            dog.time(|| {
                let q = p.scalar("q");
                let k = negative_binomial(p.scalar("r"), p.scalar("p")).inverse_cdf(q);
                Outcome::scalar(quantile(k))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Hypergeometric::inverse_cdf",
            dataset: "hypergeom_ppf",
            expected: &[Expected {
                finding: "066-statrs-poisson-inverse-cdf",
                points: expected::HYPERGEOM_PPF,
            }],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(quantile(hypergeometric(p).inverse_cdf(p.scalar("q")))))
        }),
        Check {
            function: "statrs_fix::distribution::DiscreteUniform::inverse_cdf",
            dataset: "randint_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(quantile(discrete_uniform(p).inverse_cdf(p.scalar("q")))))
        }),
        // `Bernoulli` is a one-trial `Binomial`, so its cdf and sf are the
        // patched `Binomial`'s.
        Check {
            function: "statrs_fix::distribution::Bernoulli::cdf",
            dataset: "bernoulli_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(bernoulli(p.scalar("p")).cdf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Bernoulli::sf",
            dataset: "bernoulli_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(bernoulli(p.scalar("p")).sf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Bernoulli::inverse_cdf",
            dataset: "bernoulli_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(quantile(
                    bernoulli(p.scalar("p")).inverse_cdf(p.scalar("q")),
                ))
            })
        }),
        // Patch 0006: the beta quantile solver of Milestone 5 part 59 and the
        // t and F quantiles built from x, 1 - x and ln(x / (1 - x)).
        Check {
            function: "statrs_fix::function::beta::inv_beta_reg",
            dataset: "betaincinv",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta::inv_beta_reg(
                    p.scalar("a"),
                    p.scalar("b"),
                    p.scalar("p"),
                ))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Beta::inverse_cdf",
            dataset: "betaincinv",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).inverse_cdf(p.scalar("p")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::FisherSnedecor::inverse_cdf",
            dataset: "f_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(
                    fisher_snedecor(p.scalar("d1"), p.scalar("d2")).inverse_cdf(p.scalar("p")),
                )
            })
        }),
        Check {
            function: "statrs_fix::distribution::StudentsT::inverse_cdf",
            dataset: "t_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(students_t(p.scalar("df")).inverse_cdf(p.scalar("p"))))
        }),
        // Part 79: the binomial pmf and log pmf in Loader's form, and
        // `Bernoulli`'s through them.
        Check {
            function: "statrs_fix::distribution::Binomial::pmf",
            dataset: "binom_pmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).pmf(count(p.scalar("k"))))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Binomial::ln_pmf",
            dataset: "binom_logpmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let k = count(p.scalar("k"));
                Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).ln_pmf(k))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Bernoulli::pmf",
            dataset: "bernoulli_pmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(bernoulli(p.scalar("p")).pmf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Bernoulli::ln_pmf",
            dataset: "bernoulli_logpmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(bernoulli(p.scalar("p")).ln_pmf(count(p.scalar("k")))))
        }),
        // Part 121 (patch 0002): six special functions, and the
        // hypergeometric pmf, which is made of binomial coefficients.
        Check {
            function: "statrs_fix::function::beta::ln_beta",
            dataset: "betaln",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(beta::ln_beta(p.scalar("a"), p.scalar("b"))))),
        Check {
            function: "statrs_fix::function::beta::beta",
            dataset: "beta",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(beta::beta(p.scalar("a"), p.scalar("b"))))),
        Check {
            function: "statrs_fix::function::factorial::binomial",
            dataset: "binom",
            expected: &[],
        }
        .run_on(whole_binom(), |p| {
            dog.time(|| {
                Outcome::scalar(factorial::binomial(
                    count(p.scalar("n")),
                    count(p.scalar("k")),
                ))
            })
        }),
        Check {
            function: "statrs_fix::function::logistic::logistic",
            dataset: "expit",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(logistic::logistic(p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::logistic::logit",
            dataset: "logit",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(logistic::logit(p.scalar("p"))))),
        Check {
            function: "statrs_fix::function::gamma::ln_gamma",
            dataset: "gammaln",
            expected: &[],
        }
        .run_on(gamma_not_negative(), |p| {
            dog.time(|| Outcome::scalar(gamma::ln_gamma(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::Hypergeometric::pmf",
            dataset: "hypergeom_pmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(hypergeometric(p).pmf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::function::beta::checked_ln_beta",
            dataset: "betaln",
            expected: &[],
        }
        .run(|p| {
            dog.time(
                || match beta::checked_ln_beta(p.scalar("a"), p.scalar("b")) {
                    Ok(v) => Outcome::scalar(v),
                    Err(e) => Outcome::Error(format!("{e:?}")),
                },
            )
        }),
        Check {
            function: "statrs_fix::function::beta::checked_beta",
            dataset: "beta",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| match beta::checked_beta(p.scalar("a"), p.scalar("b")) {
                Ok(v) => Outcome::scalar(v),
                Err(e) => Outcome::Error(format!("{e:?}")),
            })
        }),
        Check {
            function: "statrs_fix::function::logistic::checked_logit",
            dataset: "logit",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                logistic::checked_logit(p.scalar("p"))
                    .map_or_else(|| Outcome::Error("None".into()), Outcome::scalar)
            })
        }),
        // Part 122 (patch 0003): the densities, and the normal density that
        // Student's t takes for infinite degrees of freedom.
        Check {
            function: "statrs_fix::distribution::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma_dist(p.scalar("a")).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Erlang::pdf",
            dataset: "gamma_pdf",
            expected: &[],
        }
        .run_on(integer_shapes("gamma_pdf"), |p| {
            dog.time(|| Outcome::scalar(erlang(p.scalar("a")).pdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::ChiSquared::pdf",
            dataset: "chi2_pdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(chi_squared(0.5 * p.scalar("df")).pdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::StudentsT::pdf",
            dataset: "t_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(students_t(p.scalar("df")).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::StudentsT::ln_pdf",
            dataset: "t_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(students_t(p.scalar("df")).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).pdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::normal::pdf_unchecked",
            dataset: "norm_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(normal::pdf_unchecked(p.scalar("x"), 0.0, 1.0)))),
        Check {
            function: "statrs_fix::distribution::normal::ln_pdf_unchecked",
            dataset: "norm_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(normal::ln_pdf_unchecked(p.scalar("x"), 0.0, 1.0)))),
        // Part 123 (patch 0004): the multivariate normal density, the variance and standard
        // deviation of Student's t, the geometric mean and the online skewness.
        Check {
            function: "statrs_fix::distribution::MultivariateNormal::ln_pdf",
            dataset: "multivariate_normal_logpdf",
            expected: &[],
        }
        .run(|p| {
            let (x, mean, cov) = mvn_inputs(p);
            let (mean, cov) = (mean.as_slice().to_vec(), cov.as_slice().to_vec());
            dog.time(|| match MultivariateNormal::new(mean, cov) {
                Ok(d) => Outcome::scalar(d.ln_pdf(&x)),
                Err(e) => Outcome::Error(e.to_string()),
            })
        }),
        Check {
            function: "statrs_fix::distribution::MultivariateNormal::new_from_nalgebra",
            dataset: "multivariate_normal_logpdf_near",
            expected: &[],
        }
        .run(|p| {
            let (x, mean, cov) = mvn_inputs(p);
            let d = MultivariateNormal::new_from_nalgebra(mean, cov).expect("positive definite");
            dog.time(|| Outcome::scalar(d.ln_pdf(&x)))
        }),
        Check {
            function: "statrs_fix::distribution::MultivariateNormal::new_from_cholesky",
            dataset: "multivariate_normal_logpdf_near",
            expected: &[],
        }
        .run(|p| {
            let (x, mean, cov) = mvn_inputs(p);
            let chol = Cholesky::new(cov).expect("positive definite");
            let d = MultivariateNormal::new_from_cholesky(mean, chol).expect("equal dimensions");
            dog.time(|| Outcome::scalar(d.ln_pdf(&x)))
        }),
        Check {
            function: "statrs_fix::distribution::MultivariateStudent::new (infinite freedom)",
            dataset: "multivariate_normal_logpdf",
            expected: &[],
        }
        .run(|p| {
            let (x, mean, cov) = mvn_inputs(p);
            let (mean, cov) = (mean.as_slice().to_vec(), cov.as_slice().to_vec());
            dog.time(
                || match MultivariateStudent::new(mean, cov, f64::INFINITY) {
                    Ok(d) => Outcome::scalar(d.ln_pdf(&x)),
                    Err(e) => Outcome::Error(e.to_string()),
                },
            )
        }),
        Check {
            function: "statrs_fix::distribution::StudentsT::variance (and mean, skewness)",
            dataset: "t_moment",
            expected: &[],
        }
        .run(|p| dog.time(|| t_moment(p, |d| d.variance().map(f64::sqrt)))),
        Check {
            function: "statrs_fix::distribution::StudentsT::std_dev (and mean, skewness)",
            dataset: "t_moment",
            expected: &[],
        }
        .run(|p| dog.time(|| t_moment(p, StudentsT::std_dev))),
        Check {
            function: "statrs_fix::statistics::Statistics::geometric_mean",
            dataset: "gmean",
            expected: &[],
        }
        .run(|p| dog.time(|| geometric_mean(p))),
        Check {
            function: "statrs_fix::statistics::Statistics::geometric_mean",
            dataset: "gmean_wide",
            expected: &[],
        }
        .run(|p| dog.time(|| geometric_mean(p))),
        Check {
            function: "statrs_fix::statistics::OnlineSkewness::skewness",
            dataset: "skew",
            expected: &[],
        }
        .run(|p| dog.time(|| skewness(p))),
        Check {
            function: "statrs_fix::statistics::OnlineSkewness::skewness",
            dataset: "skew_offset",
            expected: &[],
        }
        .run(|p| dog.time(|| skewness(p))),
        Check {
            function: "statrs_fix::statistics::OnlineSkewness::mean",
            dataset: "ttest_1samp",
            expected: &[],
        }
        .run(|p| dog.time(|| ttest_from_moments(p))),
        Check {
            function: "statrs_fix::statistics::OnlineSkewness::variance",
            dataset: "ttest_1samp",
            expected: &[],
        }
        .run(|p| dog.time(|| ttest_from_moments(p))),
        // Part 126: the other continuous distributions.
        Check {
            function: "statrs_fix::distribution::Exp::cdf",
            dataset: "expon_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(exponential().cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Exp::sf",
            dataset: "expon_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(exponential().sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Exp::inverse_cdf",
            dataset: "expon_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(exponential().inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Weibull::cdf",
            dataset: "weibull_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(weibull(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Weibull::sf",
            dataset: "weibull_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(weibull(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Weibull::inverse_cdf",
            dataset: "weibull_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(weibull(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Pareto::cdf",
            dataset: "pareto_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(pareto(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Pareto::sf",
            dataset: "pareto_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(pareto(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Pareto::inverse_cdf",
            dataset: "pareto_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(pareto(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Gumbel::cdf",
            dataset: "gumbel_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gumbel(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Gumbel::sf",
            dataset: "gumbel_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gumbel(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Gumbel::inverse_cdf",
            dataset: "gumbel_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gumbel(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Laplace::cdf",
            dataset: "laplace_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(laplace(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Laplace::sf",
            dataset: "laplace_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(laplace(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Laplace::inverse_cdf",
            dataset: "laplace_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(laplace(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Cauchy::cdf",
            dataset: "cauchy_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(cauchy(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Cauchy::sf",
            dataset: "cauchy_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(cauchy(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Cauchy::inverse_cdf",
            dataset: "cauchy_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(cauchy(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Levy::cdf",
            dataset: "levy_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(levy(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Levy::sf",
            dataset: "levy_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(levy(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Levy::inverse_cdf",
            dataset: "levy_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(levy(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Triangular::cdf",
            dataset: "triang_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(triangular(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Triangular::sf",
            dataset: "triang_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(triangular(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Triangular::inverse_cdf",
            dataset: "triang_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(triangular(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::Uniform::cdf",
            dataset: "uniform_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(uniform(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Uniform::sf",
            dataset: "uniform_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(uniform(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Uniform::inverse_cdf",
            dataset: "uniform_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(uniform(p).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::InverseGamma::inverse_cdf",
            dataset: "invgamma_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(inverse_gamma(p.scalar("a")).inverse_cdf(p.scalar("p"))))
        }),
        Check {
            function: "statrs_fix::distribution::Chi::inverse_cdf",
            dataset: "chi_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi(p.scalar("k")).inverse_cdf(p.scalar("p"))))),
        Check {
            function: "statrs_fix::distribution::ContinuousCDF::try_inverse_cdf (the default)",
            dataset: "rv_continuous_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| user_quantile(p))),
        Check {
            function: "statrs_fix::distribution::Dirac::inverse_cdf (the default)",
            dataset: "dirac_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(dirac(p.scalar("v")).inverse_cdf(p.scalar("p"))))),
        // Part 126 (section 12 of the patch): more densities, a variance and the harmonic mean.
        Check {
            function: "statrs_fix::distribution::Exp::pdf",
            dataset: "expon_pdf",
            expected: &[],
        }
        .run(|p| {
            let d = Exp::new(p.scalar("rate")).expect("valid parameters");
            dog.time(|| Outcome::scalar(d.pdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::InverseGamma::pdf",
            dataset: "invgamma_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(inverse_gamma(p.scalar("a")).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Chi::pdf",
            dataset: "chi_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi(p.scalar("k")).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::FisherSnedecor::pdf",
            dataset: "f_pdf",
            expected: &[],
        }
        .run(|p| {
            let d = fisher_snedecor(p.scalar("d1"), p.scalar("d2"));
            dog.time(|| Outcome::scalar(d.pdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::Dirichlet::ln_pdf",
            dataset: "dirichlet_logpdf",
            expected: &[],
        }
        .run(|p| {
            let d = Dirichlet::new(p.inputs["alpha"].clone()).expect("valid parameters");
            let x = DVector::from_vec(p.inputs["x"].clone());
            dog.time(|| Outcome::scalar(d.ln_pdf(&x)))
        }),
        Check {
            function: "statrs_fix::distribution::MultivariateStudent::ln_pdf",
            dataset: "multivariate_t_logpdf",
            expected: &[],
        }
        .run(|p| {
            let (x, location, scale) = block_inputs(p, "loc", "shape");
            dog.time(|| {
                match MultivariateStudent::new_from_nalgebra(location, scale, p.scalar("df")) {
                    Ok(d) => Outcome::scalar(d.ln_pdf(&x)),
                    Err(e) => Outcome::Error(e.to_string()),
                }
            })
        }),
        Check {
            function: "statrs_fix::distribution::MultivariateStudent::variance",
            dataset: "t_moment",
            expected: &[],
        }
        .run_on(second_moments_at_zero(), |p| dog.time(|| mvt_variance(p))),
        Check {
            function: "statrs_fix::statistics::Statistics::harmonic_mean",
            dataset: "hmean",
            expected: &[],
        }
        .run(|p| dog.time(|| harmonic_mean(p))),
        // Section 13 of the patch: the discrete distributions.
        Check {
            function: "statrs_fix::distribution::Poisson::pmf",
            dataset: "poisson_pmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(poisson(p.scalar("lambda")).pmf(count(p.scalar("k")))))
        }),
        Check {
            function: "statrs_fix::distribution::Poisson::ln_pmf",
            dataset: "poisson_logpmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(poisson(p.scalar("lambda")).ln_pmf(count(p.scalar("k")))))
        }),
        Check {
            function: "statrs_fix::distribution::Poisson::try_inverse_cdf",
            dataset: "poisson_ppf",
            expected: &[Expected {
                finding: "066-statrs-poisson-inverse-cdf",
                points: expected::POISSON_PPF,
            }],
        }
        .run(|p| {
            dog.time(|| {
                checked_quantile(poisson(p.scalar("lambda")).try_inverse_cdf(p.scalar("p")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Geometric::pmf",
            dataset: "geom_pmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(geometric(p.scalar("p")).pmf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Geometric::ln_pmf",
            dataset: "geom_logpmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(geometric(p.scalar("p")).ln_pmf(count(p.scalar("k")))))
        }),
        Check {
            function: "statrs_fix::distribution::Geometric::cdf",
            dataset: "geom_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(geometric(p.scalar("p")).cdf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Geometric::sf",
            dataset: "geom_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(geometric(p.scalar("p")).sf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Geometric::inverse_cdf",
            dataset: "geom_ppf",
            expected: &[Expected {
                finding: "069-statrs-discrete-inverse-cdf-at-one",
                points: expected::GEOM_PPF_AT_ONE,
            }],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(quantile(
                    geometric(p.scalar("p")).inverse_cdf(p.scalar("q")),
                ))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Geometric::try_inverse_cdf",
            dataset: "geom_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| checked_quantile(geometric(p.scalar("p")).try_inverse_cdf(p.scalar("q"))))
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::pmf",
            dataset: "nbinom_pmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(
                    negative_binomial(p.scalar("r"), p.scalar("p")).pmf(count(p.scalar("k"))),
                )
            })
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::ln_pmf",
            dataset: "nbinom_logpmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(
                    negative_binomial(p.scalar("r"), p.scalar("p")).ln_pmf(count(p.scalar("k"))),
                )
            })
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::try_inverse_cdf",
            dataset: "nbinom_ppf",
            expected: &[Expected {
                finding: "066-statrs-poisson-inverse-cdf",
                points: expected::NBINOM_PPF,
            }],
        }
        .run(|p| {
            dog.time(|| {
                checked_quantile(
                    negative_binomial(p.scalar("r"), p.scalar("p")).try_inverse_cdf(p.scalar("q")),
                )
            })
        }),
        Check {
            function: "statrs_fix::distribution::Hypergeometric::ln_pmf",
            dataset: "hypergeom_logpmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(hypergeometric(p).ln_pmf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Hypergeometric::cdf",
            dataset: "hypergeom_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(hypergeometric(p).cdf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Hypergeometric::sf",
            dataset: "hypergeom_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(hypergeometric(p).sf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::DiscreteUniform::pmf",
            dataset: "randint_pmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(discrete_uniform(p).pmf(whole(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::DiscreteUniform::ln_pmf",
            dataset: "randint_logpmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(discrete_uniform(p).ln_pmf(whole(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::DiscreteUniform::cdf",
            dataset: "randint_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(discrete_uniform(p).cdf(whole(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::DiscreteUniform::sf",
            dataset: "randint_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(discrete_uniform(p).sf(whole(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Categorical::pmf",
            dataset: "categorical_pmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(categorical(p).pmf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Categorical::ln_pmf",
            dataset: "categorical_logpmf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(categorical(p).ln_pmf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Categorical::cdf",
            dataset: "categorical_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(categorical(p).cdf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Categorical::sf",
            dataset: "categorical_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(categorical(p).sf(count(p.scalar("k")))))),
        Check {
            function: "statrs_fix::distribution::Categorical::inverse_cdf",
            dataset: "categorical_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(quantile(categorical(p).inverse_cdf(p.scalar("q")))))),
        Check {
            function: "statrs_fix::distribution::Multinomial::pmf",
            dataset: "multinomial_pmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let (dist, x) = multinomial(p);
                Outcome::scalar(dist.pmf(&x))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Multinomial::ln_pmf",
            dataset: "multinomial_logpmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let (dist, x) = multinomial(p);
                Outcome::scalar(dist.ln_pmf(&x))
            })
        }),
        // The constructor that the two checks above use.
        Check {
            function: "statrs_fix::distribution::Multinomial::new_from_nalgebra",
            dataset: "multinomial_pmf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let (dist, x) = multinomial(p);
                Outcome::scalar(dist.pmf(&x))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Empirical::cdf",
            dataset: "empirical_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(empirical(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Empirical::sf",
            dataset: "empirical_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(empirical(p).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Empirical::inverse_cdf",
            dataset: "empirical_ppf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(empirical(p).inverse_cdf(p.scalar("p"))))),
        // `empirical` builds the sample with `add`.
        Check {
            function: "statrs_fix::distribution::Empirical::add",
            dataset: "empirical_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(empirical(p).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Empirical::remove",
            dataset: "empirical_ppf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let mut sample = empirical(p);
                sample.add(0.25);
                sample.add(p.inputs["s"][0]);
                sample.remove(0.25);
                sample.remove(p.inputs["s"][0]);
                Outcome::scalar(sample.inverse_cdf(p.scalar("p")))
            })
        }),
        // Section 14 of the patch.
        Check {
            function: "statrs_fix::function::factorial::ln_binomial",
            dataset: "log_binom",
            expected: &[],
        }
        .run(|p| {
            let (n, k) = (count(p.scalar("n")), count(p.scalar("k")));
            dog.time(|| Outcome::scalar(factorial::ln_binomial(n, k)))
        }),
        Check {
            function: "statrs_fix::function::factorial::multinomial",
            dataset: "multinomial_coefficient",
            expected: &[],
        }
        .run(|p| {
            let x: Vec<u64> = p.inputs["x"].iter().copied().map(count).collect();
            dog.time(|| Outcome::scalar(factorial::multinomial(x.iter().sum(), &x)))
        }),
        // `multinomial` calls it.
        Check {
            function: "statrs_fix::function::factorial::checked_multinomial",
            dataset: "multinomial_coefficient",
            expected: &[],
        }
        .run(|p| {
            let x: Vec<u64> = p.inputs["x"].iter().copied().map(count).collect();
            dog.time(
                || match factorial::checked_multinomial(x.iter().sum(), &x) {
                    Some(y) => Outcome::scalar(y),
                    None => Outcome::Error("None".to_owned()),
                },
            )
        }),
        // Section 15 of the patch.
        Check {
            function: "statrs_fix::statistics::OrderStatistics::ranks",
            dataset: "rankdata",
            expected: &[],
        }
        .run(|p| {
            let tie_breaker = match p.scalar("method") {
                0.0 => RankTieBreaker::Average,
                1.0 => RankTieBreaker::Min,
                2.0 => RankTieBreaker::Max,
                _ => RankTieBreaker::First,
            };
            Outcome::Value(vec![Data::new(p.inputs["x"].clone()).ranks(tie_breaker)])
        }),
        // Section 16 of the patch.
        Check {
            function: "statrs_fix::function::gamma::gamma",
            dataset: "gamma",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::gamma(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Normal::ln_cdf",
            dataset: "norm_logcdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(Normal::standard().ln_cdf(p.scalar("x"))))),
        // The logarithm of the upper tail at -x is that of the cdf at x.
        Check {
            function: "statrs_fix::distribution::Normal::ln_sf",
            dataset: "norm_logcdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(Normal::standard().ln_sf(-p.scalar("x"))))),
        Check {
            function: "statrs_fix::stats_tests::f_oneway::f_oneway",
            dataset: "f_oneway",
            expected: &[],
        }
        .run(|p| dog.time(|| statistic_and_pvalue(f_oneway(groups(p), NaNPolicy::Error)))),
        Check {
            function: "statrs_fix::stats_tests::fisher::fishers_exact_with_odds_ratio",
            dataset: "fisher_exact",
            expected: &[],
        }
        .run(|p| {
            let tail = alternative(p.scalar("alternative"));
            dog.time(|| statistic_and_pvalue(fishers_exact_with_odds_ratio(&table(p), tail)))
        }),
        // The p-value alone, beside the same odds ratio.
        Check {
            function: "statrs_fix::stats_tests::fisher::fishers_exact",
            dataset: "fisher_exact",
            expected: &[],
        }
        .run(|p| {
            let tail = alternative(p.scalar("alternative"));
            dog.time(|| {
                statistic_and_pvalue(fishers_exact(&table(p), tail).and_then(|pvalue| {
                    Ok((fishers_exact_with_odds_ratio(&table(p), tail)?.0, pvalue))
                }))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::ks_test::ks_onesample",
            dataset: "ks_1samp",
            expected: &[],
        }
        .run(|p| {
            let uniform = Uniform::new(0.0, 1.0).expect("valid parameters");
            let method = ks_method(p.scalar("method"));
            dog.time(|| {
                statistic_and_pvalue(ks_onesample(
                    p.inputs["x"].clone(),
                    &uniform,
                    method,
                    NaNPolicy::Error,
                ))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::ks_test::ks_twosample",
            dataset: "ks_2samp",
            expected: &[],
        }
        .run(|p| {
            let method = ks2_method(p.scalar("method"));
            dog.time(|| {
                statistic_and_pvalue(ks_twosample(
                    p.inputs["x"].clone(),
                    p.inputs["y"].clone(),
                    method,
                    NaNPolicy::Error,
                ))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::anderson_darling::anderson_darling",
            dataset: "anderson",
            expected: &[],
        }
        .run(|p| {
            let x = &p.inputs["x"];
            let uniform = Uniform::new(0.0, 1.0).expect("valid parameters");
            dog.time(|| {
                statistic_and_pvalue(if p.scalar("dist") == 0.0 {
                    anderson_darling(x, &uniform)
                } else {
                    anderson_darling(x, &exponential())
                })
            })
        }),
        Check {
            function: "statrs_fix::density::kde::kde_pdf",
            dataset: "gaussian_kde",
            expected: &[],
        }
        .run_on(at_bandwidth("gaussian_kde", neighbour_1d), |p| {
            dog.time(|| density_1d(p))
        }),
        Check {
            function: "statrs_fix::density::kde::kde_pdf (two dimensions)",
            dataset: "gaussian_kde_2d",
            expected: &[],
        }
        .run_on(at_bandwidth("gaussian_kde_2d", neighbour_2d), |p| {
            dog.time(|| density_2d(p))
        }),
        Check {
            function: "statrs_fix::density::knn::knn_pdf",
            dataset: "knn_density",
            expected: &[],
        }
        .run(|p| dog.time(|| density_from_neighbours(p))),
        Check {
            function: "statrs_fix::distribution::Weibull::pdf",
            dataset: "weibull_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(weibull(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Weibull::ln_pdf",
            dataset: "weibull_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(weibull(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Pareto::pdf",
            dataset: "pareto_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(pareto(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Pareto::ln_pdf",
            dataset: "pareto_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(pareto(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Gumbel::pdf",
            dataset: "gumbel_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gumbel(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Gumbel::ln_pdf",
            dataset: "gumbel_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gumbel(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Laplace::pdf",
            dataset: "laplace_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(laplace(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Laplace::ln_pdf",
            dataset: "laplace_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(laplace(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Cauchy::pdf",
            dataset: "cauchy_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(cauchy(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Cauchy::ln_pdf",
            dataset: "cauchy_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(cauchy(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Levy::pdf",
            dataset: "levy_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(levy(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Levy::ln_pdf",
            dataset: "levy_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(levy(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Triangular::pdf",
            dataset: "triang_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(triangular(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Triangular::ln_pdf",
            dataset: "triang_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(triangular(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Uniform::pdf",
            dataset: "uniform_pdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(uniform(p).pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Uniform::ln_pdf",
            dataset: "uniform_logpdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(uniform(p).ln_pdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Dirichlet::variance",
            dataset: "dirichlet_cov",
            expected: &[],
        }
        .run(|p| dog.time(|| dirichlet_covariance(p))),
        Check {
            function: "statrs_fix::distribution::Hypergeometric::mode",
            dataset: "hypergeom_mode",
            expected: &[],
        }
        .run(|p| dog.time(|| hypergeometric_mode(p))),
        Check {
            function: "statrs_fix::distribution::DiscreteUniform::mean (and variance, mode)",
            dataset: "randint_stats",
            expected: &[],
        }
        .run(|p| dog.time(|| discrete_uniform_moments(p))),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::cdf (and pmf, sf, inverse_cdf) at r = 0",
            dataset: "nbinom_zero",
            expected: &[],
        }
        .run(|p| dog.time(|| no_successes(p))),
    ];
    finish("statrs-fix", &results);
    // The worst relative error on the points that pass, per check, rounded
    // up: the verified accuracy documented in `statrs_fix`. They notice a
    // loss of accuracy that the dataset tolerances would not (`erfc` with
    // the old interval constants: 1.0e-10 on `erfc`; tolerance 1e-13).
    let bounds = [
        3e-16, 4e-16, 8e-15, 3e-13, 3e-13, 3e-13, 3e-13, 2e-13, 2e-13, 2e-12, 2e-13, 2e-13, 1e-12,
        3e-15, 1e-13, 1e-13, 1e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 1e-13,
        3e-13, 2e-13, 2e-13, 2e-13, 1e-13, 2e-13, 2e-13, 4e-13, 2e-14, 2e-13, 2e-13, 2e-13, 1e-13,
        1e-13, 2e-13, 4e-13, 3e-13, 2e-13, 3e-13, 3e-13,
        // Part 77: the gamma quantiles, the discrete ones (exact),
        // `Binomial::p` (its `sf`) and `Bernoulli` cdf and sf (the patched
        // `Binomial`'s).
        7e-14, 7e-14, 6e-14, 0.0, 0.0, 2e-13, 0.0, 0.0, 0.0, 0.0, 9e-14, 0.0,
        // Part 78: `inv_beta_reg` and the beta, F and t quantiles.
        8e-14, 8e-14, 6e-14, 8e-14,
        // Part 79: the binomial and Bernoulli pmf and log pmf.
        6e-14, 3e-16, 3e-14, 2e-16,
        // Part 121: ln_beta (its worst point is where ln B is 0.0024), beta,
        // binomial, logistic, logit, ln_gamma and the hypergeometric pmf.
        8e-14, 3e-15, 7e-16, 3e-16, 3e-16, 4e-16, 5e-14, // Their `checked_` forms.
        8e-14, 3e-15, 3e-16, // Part 122: the densities.
        7e-14, 7e-14, 2e-13, 8e-14, 2e-15, 6e-14, 6e-14, 3e-16,
        // Part 123: the multivariate normal, Student's t moments, geometric mean, skewness.
        3e-16, 2e-12, 2e-12, 3e-16, 5e-16, 3e-16, 2e-14, 2e-13, 3e-16, 3e-16, 2e-12, 2e-12,
        // Part 126: cdf, sf and quantile of Exp, Weibull, Pareto, Gumbel, Laplace, Cauchy, Levy,
        // Triangular and Uniform, then the quantiles of InverseGamma, Chi and the default.
        3e-16, 0.0, 3e-16, 3e-16, 7e-14, 2e-15, 3e-16, 7e-16, 3e-16, 6e-14, 3e-16, 6e-16, 3e-16,
        3e-16, 4e-16, 4e-16, 4e-16, 4e-16, 7e-14, 3e-16, 2e-15, 3e-16, 3e-16, 6e-16, 3e-16, 3e-16,
        0.0, 1.3e-13, 3e-14, 9e-16, 0.0,
        // Section 12 of the patch: the densities of Exp, InverseGamma, Chi, FisherSnedecor,
        // Dirichlet and the multivariate t, the variance of the last, the harmonic mean.
        5e-16, 7e-14, 1.2e-13, 8e-14, 8e-15, 7e-16, 3e-16, 3e-16,
        // Section 13: Poisson, Geometric, NegativeBinomial, Hypergeometric, DiscreteUniform,
        // Categorical (its cdf is the nearest double), Multinomial and Empirical (exact).
        1.2e-13, 5e-16, 0.0, 5e-14, 3e-16, 3e-16, 7e-14, 0.0, 0.0, 5e-14, 6e-16, 0.0, 2e-15, 3e-14,
        3e-14, 3e-16, 2e-16, 3e-16, 3e-16, 2e-16, 2e-16, 1e-16, 2e-16, 0.0, 5e-14, 4e-16, 5e-14,
        0.0, 0.0, 0.0, 0.0, 0.0,
        // Section 14: ln_binomial and the multinomial coefficient.
        3e-16, 2.2e-15, 2.2e-15, // Section 15: ranks (exact).
        0.0,
        // Section 16: gamma, the logarithms of the normal cdf and sf, f_oneway, Fisher's test (twice),
        // the Kolmogorov-Smirnov tests, Anderson-Darling, kde_pdf (twice) and knn_pdf.
        7e-16, 3e-13, 3e-13, 7e-14, 2e-14, 2e-14, 2e-14, 2e-14, 2e-13, 4e-16, 4e-16, 3e-16,
        // Section 17: pdf and ln_pdf of Weibull, Pareto, Gumbel, Laplace, Cauchy, Levy, Triangular and
        // Uniform, Dirichlet's covariance, the hypergeometric mode, the discrete uniform moments
        // and the negative binomial distribution at r = 0.
        6e-14, 5e-15, 3e-14, 3e-16, 4e-14, 2e-15, 3e-16, 2e-16, 3e-16, 5e-16, 5e-16, 5e-16, 2e-16,
        2e-16, 0.0, 0.0, 4e-16, 0.0, 2e-16, 0.0,
    ];
    assert_eq!(results.len(), bounds.len());
    for (result, bound) in results.iter().zip(bounds) {
        let worst = result
            .points
            .iter()
            .filter(|p| !p.verdict.is_crate_failure())
            .map(|p| p.error)
            .fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{} on {}: worst relative error {worst:e} > {bound:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// Where the patch changes nothing, the copies must answer exactly as statrs
/// does: the errors, the NaN policies, the special values and parameters
/// that the reference data does not reach (non-standard normals, `ddof`
/// left out, `min`, `max`, `default`).
#[test]
fn statrs_fix_agrees_with_statrs_where_unchanged() {
    // One watched call: it makes a few dozen calls of milliseconds.
    Watchdog::start("statrs_fix_agrees_with_statrs_where_unchanged").time(agree_where_unchanged);
}

/// The body of [`statrs_fix_agrees_with_statrs_where_unchanged`].
fn agree_where_unchanged() {
    use statrs::distribution::{LogNormal as UpLogNormal, Normal as UpNormal};
    use statrs::statistics::{Max, Min};
    use statrs::stats_tests::Alternative;
    use statrs::stats_tests::chisquare::chisquare as up_chisquare;
    use statrs::stats_tests::mannwhitneyu::{MannWhitneyUMethod, mannwhitneyu as up_mannwhitneyu};
    use statrs::stats_tests::skewtest::skewtest as up_skewtest;
    use statrs::stats_tests::ttest_onesample::ttest_onesample as up_ttest;

    /// Equal, with NaN equal to NaN.
    fn same(a: f64, b: f64) -> bool {
        a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
    }

    // `logistic` from -705 up (at -705 the two forms differ in the last bit)
    // and `logit` away from 1/2, with its errors.
    for x in [f64::NAN, -705.0, -700.0, -1.0, 0.0, 1.0, 800.0] {
        assert!(
            same(
                logistic::logistic(x),
                statrs::function::logistic::logistic(x)
            ),
            "logistic({x})"
        );
    }
    for p in [0.0, 1e-300, 0.1, 0.24, 0.76, 0.9, 1.0] {
        assert!(
            same(logistic::logit(p), statrs::function::logistic::logit(p)),
            "logit({p})"
        );
    }
    for p in [-1.0, -5e-324, 1.0000000000000002, f64::NAN] {
        assert_eq!(logistic::checked_logit(p), None, "logit({p})");
    }
    // The errors of the complete beta function.
    for (a, b) in [(0.0, 1.0), (-1.0, 1.0), (1.0, 0.0), (1.0, -1.0), (0.0, 0.0)] {
        let up = statrs::function::beta::checked_beta(a, b);
        assert!(up.is_err());
        assert_eq!(beta::checked_beta(a, b), up, "beta({a}, {b})");
        assert_eq!(beta::checked_ln_beta(a, b), up, "ln_beta({a}, {b})");
    }
    // Special values of erf and erfc, and erf's two series below 0.5.
    for x in [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.0,
        -0.0,
        1e-11,
        -1e-11,
        0.3,
        -0.3,
    ] {
        assert!(same(erf::erf(x), statrs::function::erf::erf(x)), "erf({x})");
    }
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.3, -0.3] {
        assert!(
            same(erf::erfc(x), statrs::function::erf::erfc(x)),
            "erfc({x})"
        );
    }
    // digamma away from its root and from x < 0, where the patch changes
    // nothing.
    for x in [
        f64::NAN,
        f64::NEG_INFINITY,
        f64::INFINITY,
        0.0,
        -1.0,
        -7.0,
        1e-7,
        0.5,
        2.0,
        20.0,
    ] {
        assert!(
            same(gamma::digamma(x), statrs::function::gamma::digamma(x)),
            "digamma({x})"
        );
    }

    // Normal and LogNormal: parameter errors, other parameters, min and max.
    for (m, s) in [(f64::NAN, 1.0), (0.0, f64::NAN), (0.0, 0.0), (0.0, -1.0)] {
        assert_eq!(Normal::new(m, s).err(), UpNormal::new(m, s).err());
        assert_eq!(LogNormal::new(m, s).err(), UpLogNormal::new(m, s).err());
    }
    let (fix, up) = (
        Normal::new(1.5, 2.5).unwrap(),
        UpNormal::new(1.5, 2.5).unwrap(),
    );
    let (fix_ln, up_ln) = (
        LogNormal::new(0.5, 0.75).unwrap(),
        UpLogNormal::new(0.5, 0.75).unwrap(),
    );
    for x in [
        f64::NEG_INFINITY,
        -1.0,
        0.0,
        0.25,
        1.5,
        4.0,
        f64::INFINITY,
        f64::NAN,
    ] {
        for (got, want) in [
            (fix.cdf(x), up.cdf(x)),
            (fix.sf(x), up.sf(x)),
            (fix_ln.cdf(x), up_ln.cdf(x)),
            (fix_ln.sf(x), up_ln.sf(x)),
        ] {
            assert!(
                same(got, want) || (got - want).abs() <= 1e-9 * want.abs(),
                "{got} != {want} at {x}"
            );
        }
    }
    assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
    assert!(same(fix_ln.min(), up_ln.min()) && same(fix_ln.max(), up_ln.max()));
    assert_eq!(Normal::default(), Normal::standard());

    // The tests' errors and NaN policies (`skewtest`'s values: `hypothesis.rs`).
    let with_nan = vec![1.0, f64::NAN, 2.0, 4.0, 3.0, 8.0, 5.0, 9.0, 6.0, 0.5];
    for policy in [NaNPolicy::Propogate, NaNPolicy::Error, NaNPolicy::Emit] {
        let (fix, up) = (
            ttest_onesample(with_nan.clone(), 2.0, Alternative::Less, policy),
            up_ttest(with_nan.clone(), 2.0, Alternative::Less, policy),
        );
        assert_eq!(fix.map(|(t, _)| t.to_bits()), up.map(|(t, _)| t.to_bits()));
    }
    for short in [vec![1.0], vec![1.0, f64::NAN]] {
        assert_eq!(
            ttest_onesample(short.clone(), 0.0, Alternative::TwoSided, NaNPolicy::Emit).err(),
            up_ttest(short, 0.0, Alternative::TwoSided, NaNPolicy::Emit).err()
        );
    }
    let seven = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
    for policy in [NaNPolicy::Propogate, NaNPolicy::Error] {
        let fix = skewtest(with_nan.clone(), Alternative::Less, policy);
        let up = up_skewtest(with_nan.clone(), Alternative::Less, policy);
        assert_eq!(fix.map(|(z, _)| z.to_bits()), up.map(|(z, _)| z.to_bits()));
    }
    assert_eq!(
        skewtest(seven.clone(), Alternative::TwoSided, NaNPolicy::Error).err(),
        up_skewtest(seven, Alternative::TwoSided, NaNPolicy::Error).err()
    );
    let obs = [10, 20, 30];
    for (f_exp, ddof) in [
        (None, None),
        (None, Some(1)),
        (None, Some(2)),
        (Some(&[10.0, 20.0][..]), None),
        (Some(&[10.0, 20.0, 31.0][..]), None),
    ] {
        let (fix, up) = (
            chisquare(&obs, f_exp, ddof),
            up_chisquare(&obs, f_exp, ddof),
        );
        assert_eq!(fix.map(|(c, _)| c.to_bits()), up.map(|(c, _)| c.to_bits()));
    }
    assert_eq!(
        chisquare(&[5], None, None).err(),
        up_chisquare(&[5], None, None).err()
    );
    let x = [1.0, 2.0, f64::NAN];
    for (x, y) in [
        (&[][..], &[1.0][..]),
        (&[1.0][..], &[][..]),
        (&x[..], &[1.0][..]),
        (&[1.0, 2.0][..], &[2.0, 3.0][..]),
    ] {
        assert_eq!(
            mannwhitneyu(x, y, MannWhitneyUMethod::Exact, Alternative::TwoSided).err(),
            up_mannwhitneyu(x, y, MannWhitneyUMethod::Exact, Alternative::TwoSided).err()
        );
    }

    // The incomplete gamma functions: errors and NaN as before (x = 0 and
    // x = +inf, which statrs rejected, are checked in `gamma_lr_limits`).
    {
        use statrs::function::gamma as up_gamma;
        for (a, x) in [
            (0.0, 1.0),
            (-1.0, 1.0),
            (f64::INFINITY, 1.0),
            (f64::NEG_INFINITY, 1.0),
            (1.0, -1.0),
            (1.0, f64::NEG_INFINITY),
            (f64::NAN, 1.0),
            (1.0, f64::NAN),
            (f64::NAN, 0.0),
            (f64::NAN, f64::INFINITY),
            (0.0, f64::NAN),
            (f64::NAN, f64::NAN),
        ] {
            assert_eq!(
                gamma::checked_gamma_lr(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                up_gamma::checked_gamma_lr(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                "checked_gamma_lr({a}, {x})"
            );
            assert_eq!(
                gamma::checked_gamma_ur(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                up_gamma::checked_gamma_ur(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                "checked_gamma_ur({a}, {x})"
            );
        }
    }

    // The gamma family: parameter errors, the branches that do not call
    // `gamma_lr` or `gamma_ur`, other parameters, min and max.
    {
        use statrs::distribution::{
            Chi as UpChi, ChiSquared as UpChiSquared, Erlang as UpErlang, Gamma as UpGamma,
            InverseGamma as UpInverseGamma, Poisson as UpPoisson,
        };
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        for (a, b) in [
            (nan, 1.0),
            (1.0, nan),
            (0.0, 1.0),
            (1.0, -1.0),
            (inf, inf),
            (inf, 1.0),
        ] {
            assert_eq!(Gamma::new(a, b).err(), UpGamma::new(a, b).err());
            assert_eq!(
                InverseGamma::new(a, b).err(),
                UpInverseGamma::new(a, b).err()
            );
            assert_eq!(ChiSquared::new(a).err(), UpChiSquared::new(a).err());
            assert_eq!(Poisson::new(a).err(), UpPoisson::new(a).err());
        }
        assert_eq!(Erlang::new(0, 1.0).err(), UpErlang::new(0, 1.0).err());
        assert_eq!(Chi::new(0).err(), UpChi::new(0).err());

        let close = |got: f64, want: f64, what: &str| {
            assert!(
                same(got, want) || (got - want).abs() <= 1e-9 * want.abs(),
                "{what}: {got} != {want}"
            );
        };
        let xs = [-1.0, 0.0, 0.05, 0.5, 1.0, 2.5, 3.0, 7.0, 30.0, inf, nan];
        for (a, rate) in [(3.0, inf), (3.5, 2.0), (0.25, 0.5), (12.0, 3.0)] {
            let (fix, up) = (Gamma::new(a, rate).unwrap(), UpGamma::new(a, rate).unwrap());
            for x in xs {
                close(
                    fix.cdf(x),
                    up.cdf(x),
                    &format!("Gamma({a}, {rate}).cdf({x})"),
                );
                close(fix.sf(x), up.sf(x), &format!("Gamma({a}, {rate}).sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (a, rate) in [(2.5, 1.5), (0.5, 4.0)] {
            let (fix, up) = (
                InverseGamma::new(a, rate).unwrap(),
                UpInverseGamma::new(a, rate).unwrap(),
            );
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("InverseGamma.cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("InverseGamma.sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        let (fix, up) = (
            ChiSquared::new(7.0).unwrap(),
            UpChiSquared::new(7.0).unwrap(),
        );
        let (fix_e, up_e) = (Erlang::new(4, 0.5).unwrap(), UpErlang::new(4, 0.5).unwrap());
        let (fix_c, up_c) = (Chi::new(3).unwrap(), UpChi::new(3).unwrap());
        for x in xs {
            close(fix.cdf(x), up.cdf(x), &format!("ChiSquared.cdf({x})"));
            close(fix.sf(x), up.sf(x), &format!("ChiSquared.sf({x})"));
            close(fix_e.cdf(x), up_e.cdf(x), &format!("Erlang.cdf({x})"));
            close(fix_e.sf(x), up_e.sf(x), &format!("Erlang.sf({x})"));
            close(fix_c.cdf(x), up_c.cdf(x), &format!("Chi.cdf({x})"));
            close(fix_c.sf(x), up_c.sf(x), &format!("Chi.sf({x})"));
        }
        assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        assert!(same(fix_e.min(), up_e.min()) && same(fix_e.max(), up_e.max()));
        assert!(same(fix_c.min(), up_c.min()) && same(fix_c.max(), up_c.max()));
        let (fix, up) = (Poisson::new(4.2).unwrap(), UpPoisson::new(4.2).unwrap());
        for k in 0..20 {
            close(fix.cdf(k), up.cdf(k), &format!("Poisson.cdf({k})"));
            close(fix.sf(k), up.sf(k), &format!("Poisson.sf({k})"));
        }
        assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
    }

    // The incomplete beta function: errors as before, and NaN for a NaN or
    // infinite shape even at x = 0 and x = 1, as before.
    {
        use statrs::function::beta as up_beta;
        // Any NaN counts as the same NaN.
        let bits = |v: f64| if v.is_nan() { 0 } else { v.to_bits() };
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        for (a, b, x) in [
            (0.0, 1.0, 0.5),
            (-1.0, 1.0, 0.5),
            (f64::NEG_INFINITY, 1.0, 0.5),
            (1.0, 0.0, 0.5),
            (1.0, -2.0, 0.5),
            (1.0, 1.0, -0.5),
            (1.0, 1.0, 1.5),
            (1.0, 1.0, nan),
            (1.0, 1.0, inf),
            (0.0, -1.0, 2.0),
            (nan, 1.0, 0.5),
            (1.0, nan, 0.5),
            (nan, 1.0, 0.0),
            (1.0, nan, 1.0),
            (inf, 1.0, 0.5),
            (1.0, inf, 0.5),
            (inf, inf, 0.0),
            (inf, 2.0, 1.0),
            (2.0, 3.0, 0.0),
            (2.0, 3.0, 1.0),
        ] {
            assert_eq!(
                beta::checked_beta_reg(a, b, x)
                    .map(bits)
                    .map_err(|e| e.to_string()),
                up_beta::checked_beta_reg(a, b, x)
                    .map(bits)
                    .map_err(|e| e.to_string()),
                "checked_beta_reg({a}, {b}, {x})"
            );
        }
    }

    // The beta family: parameter errors, the branches that do not call
    // `beta_reg`, other parameters where statrs is accurate, min and max.
    {
        use statrs::distribution::{
            Beta as UpBeta, Binomial as UpBinomial, FisherSnedecor as UpFisherSnedecor,
            NegativeBinomial as UpNegativeBinomial, StudentsT as UpStudentsT,
        };
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        for (a, b) in [
            (nan, 1.0),
            (1.0, nan),
            (0.0, 1.0),
            (1.0, -1.0),
            (inf, 1.0),
            (1.0, inf),
            (-1.0, 0.0),
        ] {
            assert_eq!(Beta::new(a, b).err(), UpBeta::new(a, b).err());
            assert_eq!(
                FisherSnedecor::new(a, b).err(),
                UpFisherSnedecor::new(a, b).err()
            );
            assert_eq!(
                StudentsT::new(0.0, a, b).err(),
                UpStudentsT::new(0.0, a, b).err()
            );
            assert_eq!(
                StudentsT::new(a, 1.0, b).err(),
                UpStudentsT::new(a, 1.0, b).err()
            );
            assert_eq!(
                NegativeBinomial::new(a, b).err(),
                UpNegativeBinomial::new(a, b).err()
            );
            assert_eq!(Binomial::new(b, 5).err(), UpBinomial::new(b, 5).err());
        }
        for p in [-0.5, 1.5, 0.0, 1.0] {
            assert_eq!(Binomial::new(p, 5).err(), UpBinomial::new(p, 5).err());
            assert_eq!(
                NegativeBinomial::new(2.0, p).err(),
                UpNegativeBinomial::new(2.0, p).err()
            );
        }

        let close = |got: f64, want: f64, what: &str| {
            assert!(
                same(got, want) || (got - want).abs() <= 1e-9 * want.abs(),
                "{what}: {got} != {want}"
            );
        };
        let xs = [
            -1.0,
            0.0,
            0.1,
            0.5,
            0.9,
            1.0,
            2.5,
            7.0,
            inf,
            f64::NEG_INFINITY,
        ];
        for (a, b) in [(1.0, 1.0), (2.5, 3.0), (0.5, 0.5), (5.0, 1.5)] {
            let (fix, up) = (Beta::new(a, b).unwrap(), UpBeta::new(a, b).unwrap());
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("Beta({a}, {b}).cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("Beta({a}, {b}).sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (loc, scale, df) in [(0.0, 1.0, 3.0), (1.5, 2.0, 7.5), (0.0, 1.0, inf)] {
            let (fix, up) = (
                StudentsT::new(loc, scale, df).unwrap(),
                UpStudentsT::new(loc, scale, df).unwrap(),
            );
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("StudentsT.cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("StudentsT.sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (d1, d2) in [(3.0, 7.0), (10.0, 2.5)] {
            let (fix, up) = (
                FisherSnedecor::new(d1, d2).unwrap(),
                UpFisherSnedecor::new(d1, d2).unwrap(),
            );
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("FisherSnedecor.cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("FisherSnedecor.sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (p, n) in [(0.3, 10), (0.0, 4), (1.0, 4), (0.5, 0)] {
            let (fix, up) = (Binomial::new(p, n).unwrap(), UpBinomial::new(p, n).unwrap());
            for k in 0..12 {
                close(
                    fix.cdf(k),
                    up.cdf(k),
                    &format!("Binomial({p}, {n}).cdf({k})"),
                );
                close(fix.sf(k), up.sf(k), &format!("Binomial({p}, {n}).sf({k})"));
            }
            assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
        }
        for (r, p) in [(3.0, 0.4), (0.5, 0.5), (2.5, 1.0)] {
            let (fix, up) = (
                NegativeBinomial::new(r, p).unwrap(),
                UpNegativeBinomial::new(r, p).unwrap(),
            );
            for k in 0..12 {
                close(
                    fix.cdf(k),
                    up.cdf(k),
                    &format!("NegativeBinomial({r}, {p}).cdf({k})"),
                );
                close(
                    fix.sf(k),
                    up.sf(k),
                    &format!("NegativeBinomial({r}, {p}).sf({k})"),
                );
            }
            assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
        }
    }

    // The copies of `Hypergeometric` and `DiscreteUniform`: `new`, `min` and `max`
    // answer exactly as statrs's, and so do the cdf and sf of `DiscreteUniform`
    // up to 2^53. The probabilities that part 13 of the patch changes are checked
    // against true values in `discrete.rs`. `Bernoulli`'s `new`, `min` and
    // `max` too (its cdf and sf are the patched `Binomial`'s, checked on the
    // reference data).
    {
        use statrs::distribution::{
            Bernoulli as UpBernoulli, DiscreteUniform as UpDiscreteUniform,
            Hypergeometric as UpHypergeometric,
        };
        for (n, k, d) in [
            (10u64, 3, 4),
            (100, 50, 50),
            (1000, 1, 999),
            (5, 5, 5),
            (1 << 40, 1 << 20, 1000),
        ] {
            let fix = Hypergeometric::new(n, k, d).expect("valid parameters");
            let up = UpHypergeometric::new(n, k, d).expect("valid parameters");
            assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
        }
        for (n, k, d) in [(10, 11, 1), (10, 1, 11)] {
            assert_eq!(
                format!("{:?}", Hypergeometric::new(n, k, d).err()),
                format!("{:?}", UpHypergeometric::new(n, k, d).err())
            );
        }
        // The size of the support is at most 2^53 here.
        let far = 1_000_000_000_000_000_i64;
        for (a, b) in [(1i64, 10), (-5, 5), (0, 0), (far, far + 1024)] {
            let fix = DiscreteUniform::new(a, b).expect("valid parameters");
            let up = UpDiscreteUniform::new(a, b).expect("valid parameters");
            assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
            for x in [a - 1, a, a + 1, a / 2 + b / 2, b - 1, b, b + 1] {
                assert!(
                    same(fix.cdf(x), up.cdf(x)) && same(fix.sf(x), up.sf(x)),
                    "DiscreteUniform({a}, {b}) at {x}"
                );
            }
        }
        assert_eq!(
            format!("{:?}", DiscreteUniform::new(5, 1).err()),
            format!("{:?}", UpDiscreteUniform::new(5, 1).err())
        );
        for p in [0.0, 1e-300, 0.3, 0.5, 1.0] {
            let fix = Bernoulli::new(p).expect("valid parameters");
            let up = UpBernoulli::new(p).expect("valid parameters");
            assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
        }
        for p in [-0.1, 1.5, f64::NAN] {
            assert_eq!(
                format!("{:?}", Bernoulli::new(p).err()),
                format!("{:?}", UpBernoulli::new(p).err())
            );
        }
    }
}

/// `beta_reg` near the ends and for shapes that statrs could not take:
/// no exact 1 within 1e-15 of x = 1 (finding 019, cause 1), and the
/// closed forms for b = 1 and a = 1 at shapes far beyond the data, where
/// statrs returned 0 and 1. The true values are from mpmath at 50 digits.
#[test]
fn beta_reg_limits() {
    for (a, b, x, want) in [
        // a = 1e4, b = 0.1, x = 1 - 1e-15 (the double 0.999999999999999).
        (1e4, 0.1, 0.999999999999999, 0.9165122714031607),
        (0.5, 0.5, 0.999999999999999, 0.9999999798763621),
        // I_x(a, 1) = x^a and I_x(1, b) = 1 - (1 - x)^b, where statrs's
        // prefactor gave 0 and 1.
        (3e16, 1.0, 0.9999999999999999, 0.03576916484591414),
        (1.0, 2e16, 1e-16, 0.8646647167633873),
    ] {
        let got = beta::beta_reg(a, b, x);
        assert!(
            (got - want).abs() <= 2e-15 * want.abs(),
            "beta_reg({a}, {b}, {x}) = {got}, want {want}"
        );
    }
    // Results close to the smallest normal double, where `bgrat` underflows
    // and the sum that is left lacks up to 6e-6 of the value: the continued
    // fraction must take over.
    for (a, b, x, want) in [
        (1400.0, 2.875, 0.6, 2.060692666864571e-306),
        (1200.0, 2.875, 0.55, 2.0322253550117182e-307),
    ] {
        let got = beta::beta_reg(a, b, x);
        assert!(
            (got - want).abs() <= 2e-13 * want,
            "beta_reg({a}, {b}, {x}) = {got:e}, want {want:e}"
        );
    }
    // I_0(a, b) = 0 and I_1(a, b) = 1 exactly, also for shapes so small or
    // large that the general formulas lose them (a = 5e-324, b = 2.5 gives
    // 1 at x = 0 there, and b = 1e300 gives NaN at x = 1).
    for (a, b) in [(2.5, 3.5), (5e-324, 2.5), (1e-300, 1e300), (1e300, 0.5)] {
        assert_eq!(
            beta::beta_reg(a, b, 0.0).to_bits(),
            0f64.to_bits(),
            "I_0({a}, {b})"
        );
        assert_eq!(
            beta::beta_reg(a, b, 1.0).to_bits(),
            1f64.to_bits(),
            "I_1({a}, {b})"
        );
    }
}

/// `NegativeBinomial` cdf and sf where k + 1 is not an f64 (above 2^53) and
/// p = 1/2, so that a change of 1 in k moves them by about 1e-8 relative:
/// the pair is moved from the nearest f64 to the exact k + 1, for steps of
/// -128 to 128 (`beta_reg_xy_whole_b`). At p = 1 every count gives cdf 1
/// and sf 0. The true values are from mpmath at 50 digits by the
/// reference's `nbinom_cdf` and `nbinom_sf` routes.
#[test]
fn negative_binomial_counts_above_2_53() {
    for (r, p, k, cdf, sf) in [
        (
            1e16,
            0.5,
            9_999_999_575_735_932,
            0.001349897944257788,
            0.9986501020557422,
        ), // k + 1 - nearest f64 = 1
        (
            1e16,
            0.5,
            9_999_999_575_735_934,
            0.0013498980069335882,
            0.9986501019930664,
        ), // k + 1 - nearest f64 = -1
        (
            1e16,
            0.5,
            10_000_000_424_264_068,
            0.9986501018363769,
            0.0013498981636230949,
        ), // k + 1 - nearest f64 = 1
        (
            1e16,
            0.5,
            10_000_000_424_264_070,
            0.9986501018990527,
            0.0013498981009472907,
        ), // k + 1 - nearest f64 = -1
        (
            2e16,
            0.5,
            19_999_999_400_000_001,
            0.0013498979762319896,
            0.998650102023768,
        ), // k + 1 - nearest f64 = 2
        (
            2e16,
            0.5,
            19_999_999_400_000_005,
            0.0013498980648689585,
            0.998650101935131,
        ), // k + 1 - nearest f64 = -2
        (
            2e16,
            0.5,
            19_999_999_400_000_000,
            0.0013498979540727482,
            0.9986501020459273,
        ), // k + 1 - nearest f64 = 1
        (
            2e16,
            0.5,
            19_999_999_400_000_002,
            0.0013498979983912313,
            0.9986501020016088,
        ), // k + 1 - nearest f64 = -1
        (
            2e16,
            0.5,
            20_000_000_600_000_001,
            0.9986501019129718,
            0.0013498980870282,
        ), // k + 1 - nearest f64 = 2
        (
            2e16,
            0.5,
            20_000_000_600_000_005,
            0.9986501020016088,
            0.0013498979983912324,
        ), // k + 1 - nearest f64 = -2
        (
            2e16,
            0.5,
            20_000_000_600_000_000,
            0.9986501018908126,
            0.0013498981091874427,
        ), // k + 1 - nearest f64 = 1
        (
            2e16,
            0.5,
            20_000_000_600_000_002,
            0.998650101935131,
            0.0013498980648689574,
        ), // k + 1 - nearest f64 = -1
        (
            2e18,
            0.5,
            1_999_999_994_000_000_127,
            0.0013498983052967596,
            0.9986501016947033,
        ), // k + 1 - nearest f64 = 128
        (
            2e18,
            0.5,
            1_999_999_994_000_000_383,
            0.0013498988725735713,
            0.9986501011274265,
        ), // k + 1 - nearest f64 = -128
        (
            2e18,
            0.5,
            1_999_999_994_000_000_000,
            0.0013498980238743597,
            0.9986501019761257,
        ), // k + 1 - nearest f64 = 1
        (
            2e18,
            0.5,
            1_999_999_994_000_000_254,
            0.0013498985867192131,
            0.9986501014132808,
        ), // k + 1 - nearest f64 = -1
        (
            2e18,
            0.5,
            1_999_999_994_000_000_001,
            0.001349898026090284,
            0.9986501019739097,
        ), // k + 1 - nearest f64 = 2
        (
            2e18,
            0.5,
            1_999_999_994_000_000_253,
            0.0013498985845032882,
            0.9986501014154967,
        ), // k + 1 - nearest f64 = -2
        (
            2e18,
            0.5,
            2_000_000_006_000_000_127,
            0.9986501022420365,
            0.001349897757963481,
        ), // k + 1 - nearest f64 = 128
        (
            2e18,
            0.5,
            2_000_000_006_000_000_383,
            0.9986501028093129,
            0.001349897190687099,
        ), // k + 1 - nearest f64 = -128
        (
            2e18,
            0.5,
            2_000_000_006_000_000_000,
            0.9986501019606142,
            0.0013498980393858292,
        ), // k + 1 - nearest f64 = 1
        (
            2e18,
            0.5,
            2_000_000_006_000_000_254,
            0.9986501025234588,
            0.0013498974765411861,
        ), // k + 1 - nearest f64 = -1
        (
            2e18,
            0.5,
            2_000_000_006_000_000_001,
            0.9986501019628301,
            0.001349898037169905,
        ), // k + 1 - nearest f64 = 2
        (
            2e18,
            0.5,
            2_000_000_006_000_000_253,
            0.9986501025212429,
            0.0013498974787571093,
        ), // k + 1 - nearest f64 = -2
    ] {
        let d = negative_binomial(r, p);
        for (got, want) in [(d.cdf(k), cdf), (d.sf(k), sf)] {
            assert!(
                (got - want).abs() <= 1e-14 * want,
                "NegativeBinomial({r}, {p}) at {k}: {got}, want {want}"
            );
        }
    }
    for k in [9_007_199_254_740_994, 18_014_398_509_481_985, u64::MAX - 1] {
        let d = negative_binomial(1e6, 1.0);
        assert_eq!((d.cdf(k), d.sf(k)), (1.0, 0.0), "p = 1 at {k}");
    }
}

/// Branches of patch 0004 that the datasets do not reach: the first term of
/// DLMF 8.17.8 far in the t and F tails (`beta_reg_small_x`, with its power
/// formed directly and, below the smallest normal double, in logarithms),
/// the callers' arguments where `df + x^2` or `d1 x + d2` overflows, and the
/// rounding error of `a + b` in `d` (`beta_power_exponent`), which moves
/// `I_x(a, b)` by about 1e-11 relative here. The true values are from mpmath
/// at 250 digits (the reference's `t_cdf`, `f_cdf`, `f_sf`, `beta_cdf` and
/// `beta_sf` routes; at 50 or 60 digits, a + b = 1e140 + 1/2 rounds to b and
/// B(1/2, 1e140) comes out as Gamma(1/2)).
#[test]
fn beta_callers_far_tails_and_rounding() {
    let (a, b) = (50000000.0137, 49999999.9929);
    // Tolerance 1e-14, but 1e-13 where the power is formed in logarithms
    // (5e-14 measured: the logarithm of the subnormal base is about -709).
    for (got, want, what) in [
        (
            students_t(1.0).cdf(-1e300),
            3.1830988618379065e-301,
            "t(1) cdf(-1e300)",
        ),
        // The point where the logarithm form would be furthest off (8e-14).
        (
            students_t(1.0).cdf(-6.531305526474689e269),
            4.873602756654386e-271,
            "t(1) cdf(-6.5e269)",
        ),
        (
            students_t(0.5).cdf(-1.79e308),
            2.39703163304366e-155,
            "t(0.5) cdf(-1.79e308)",
        ),
        (
            fisher_snedecor(0.5, 0.5).sf(1e10),
            0.0017055826816746616,
            "F(0.5, 0.5) sf(1e10)",
        ),
        // d1 x / (d1 x + d2) = 3e-314 would be subnormal (5e-10 apart).
        (
            fisher_snedecor(1.0, 2e140).cdf(6e-174),
            1.9544100476116797e-87,
            "F(1, 2e140) cdf(6e-174)",
        ),
        (
            fisher_snedecor(2.0, 3.0).cdf(1e-20),
            1e-20,
            "F(2, 3) cdf(1e-20)",
        ),
        (
            beta_dist(a, b).cdf(0.50025),
            0.999999713345782,
            "Beta cdf(0.50025)",
        ),
        (
            beta_dist(a, b).sf(0.50025),
            2.8665421800751466e-07,
            "Beta sf(0.50025)",
        ),
        (
            beta_dist(a, b).cdf(0.5001),
            0.9772497565637851,
            "Beta cdf(0.5001)",
        ),
        (
            beta_dist(a, b).sf(0.5001),
            0.02275024343621494,
            "Beta sf(0.5001)",
        ),
    ] {
        let tol = if what.starts_with("t(0.5)") {
            1e-13
        } else {
            1e-14
        };
        assert!(
            (got - want).abs() <= tol * want,
            "{what} = {got}, want {want}"
        );
    }
    // Overflowing df + x^2 or d1 x + d2 (with shapes below 1.3e154, where
    // beta_reg is finite): the tails are 0 and 1 to the last bit.
    let t = students_t(1e150);
    for x in [1.5e154, 1e300] {
        assert_eq!(
            (t.cdf(-x), t.sf(-x), t.cdf(x), t.sf(x)),
            (0.0, 1.0, 1.0, 0.0),
            "t(1e150) at {x}"
        );
    }
    for (d1, d2, x) in [
        (2.0, 1e150, 1e308),
        (1e150, 1e150, 1e160),
        (1e150, 3.0, 1e300),
        (1.5e154, 1.9e154, 1.2e154),
    ] {
        let f = fisher_snedecor(d1, d2);
        assert_eq!((f.cdf(x), f.sf(x)), (1.0, 0.0), "F({d1}, {d2}) at {x}");
    }
    // Above 1.3e154 (where beta_reg gave NaN until part 78) d1 x + d2 can
    // overflow at the median: with equal freedoms x = 1 is the median, and
    // z = 1/2 exactly.
    // For t the overflow needs |x| above 1e153, far in the tails, but q is
    // no longer tiny: 1.7 at x = 1e154 and 16.6 at 3.2e153.
    let t = students_t(1.7e308);
    for x in [1e154, 3.2e153] {
        assert_eq!(
            (t.cdf(-x), t.sf(-x), t.cdf(x), t.sf(x)),
            (0.0, 1.0, 1.0, 0.0),
            "t(1.7e308) at {x}"
        );
    }
    let f = fisher_snedecor(1.7e308, 1.7e308);
    assert_eq!(
        (f.cdf(1.0), f.sf(1.0)),
        (0.5, 0.5),
        "F(1.7e308, 1.7e308) at 1"
    );
    // x out of [0, 1] while 1 - x rounds to 1.
    assert!(beta::checked_beta_reg(1.0, 1.0, -1e-300).is_err());
}

/// The limits that statrs rejected and the patch returns: P(a, 0) = 0,
/// Q(a, 0) = 1, P(a, +inf) = 1 and Q(a, +inf) = 0 (DLMF 8.2.1, 8.2.2).
#[test]
fn gamma_lr_limits() {
    for a in [1e-300, 0.01, 0.5, 1.0, 20.0, 1e6, 1e300] {
        assert_eq!(
            gamma::gamma_lr(a, 0.0).to_bits(),
            0f64.to_bits(),
            "P({a}, 0)"
        );
        assert_eq!(
            gamma::gamma_ur(a, 0.0).to_bits(),
            1f64.to_bits(),
            "Q({a}, 0)"
        );
        assert_eq!(
            gamma::gamma_lr(a, f64::INFINITY).to_bits(),
            1f64.to_bits(),
            "P({a}, inf)"
        );
        assert_eq!(
            gamma::gamma_ur(a, f64::INFINITY).to_bits(),
            0f64.to_bits(),
            "Q({a}, inf)"
        );
        assert_eq!(
            gamma::checked_gamma_lr(a, -0.0).map(f64::to_bits),
            Ok(0f64.to_bits())
        );
    }
}

/// The gamma quantile (patch 0005) beyond the reference grid, where mutation
/// testing found that the grid could not tell a sound solver from a broken
/// one: the far lower tail at shapes 1e8 and 1e10, where the tail's
/// logarithm comes from Temme's expansion (the series needs about 1e5 terms
/// there); shapes so large that every quantile rounds to the shape itself
/// (the quantile is within 1/3 + 38.5 sqrt(a) of `a`, below half its ulp,
/// for p from 5e-324 to 1 - 2^-53); quantiles of shape 9.6e-4 that are
/// subnormal or underflow; and quantiles that round to the smallest
/// subnormal or to 0. True values from the reference generator's
/// `_mp_gamma_ppf` (mpmath at 40 digits), as for `gamma_ppf`.
#[test]
fn gamma_quantile_beyond_the_grid() {
    let dog = Watchdog::start("gamma_quantile_beyond_the_grid");
    let q = |a: f64, p: f64| dog.time(|| gamma_dist(a).inverse_cdf(p));
    for (a, p, want) in [
        (1e8, 5e-324, 99615818.70014413),
        (1e8, 1e-291, 99635604.70958586),
        (1e10, 5e-324, 9996153752.336313),
        (1e10, 1e-300, 9996295747.51846),
        (1e10, 1e-291, 9996352058.210741),
        (9.6e-4, 0.6, 4.5416498666865646e-232),
        // At shapes near 1e-3 one ulp of p moves the quantile by about 1e-13,
        // so the solver's stopping test and its choice of tail at p = 1/2
        // show here. The points are ones where a solver that stops too early
        // or too late is more than 2.2e-13 off (rounding alone reaches 4e-13
        // at such shapes; before and after part 16 alike).
        (1e-3, 0.5, 5.244206408277979e-302),
        (1.2e-3, 0.4976985682339801, 1.6662479142387156e-253),
        (1.2e-3, 0.4909863510461741, 2.0304683944620655e-258),
    ] {
        let got = q(a, p);
        assert!(
            (got - want).abs() <= 2e-13 * want,
            "Gamma({a}) quantile at {p} = {got}, want {want}"
        );
    }
    let ps = [
        5e-324,
        1e-300,
        1e-291,
        1e-20,
        0.01,
        0.5,
        0.6,
        0.95,
        0.9999999999999999,
    ];
    for a in [1e40, 1e100, 1e300] {
        for p in ps {
            assert_eq!(q(a, p).to_bits(), a.to_bits(), "Gamma({a}) quantile at {p}");
        }
    }
    // Subnormal quantiles, within one step of the subnormal grid (the
    // relative accuracy of the cdf, 1e-16, is far below that step here).
    for (a, p, want) in [
        (9.6e-4, 0.5, 1.502273536e-314),
        (9.6e-4, 0.5000001, 1.502586542e-314),
    ] {
        let got = q(a, p);
        assert!(
            (got - want).abs() <= 5e-324,
            "Gamma({a}) quantile at {p} = {got}, want {want}"
        );
    }
    // Quantiles that round to 0 or to the smallest subnormals.
    for (a, p, want) in [
        (9.6e-4, 0.49, 1e-323_f64),
        (9.6e-4, 0.45, 0.0),
        (9.6e-4, 0.4, 0.0),
        (1.0000001, 5e-324, 5e-324),
        (0.9, 1e-291, 5e-324),
        (1e-300, 0.5, 0.0),
        (1e-300, 0.9, 0.0),
    ] {
        assert_eq!(
            q(a, p).to_bits(),
            want.to_bits(),
            "Gamma({a}) quantile at {p}"
        );
    }
}

/// A distribution on `0..=n` given by its cdf alone, so it takes the fix's
/// default `sf` and `inverse_cdf` (patch 0005); every statrs distribution
/// has its own `sf`.
struct CdfTable(&'static [f64]);

impl statrs::statistics::Min<i64> for CdfTable {
    fn min(&self) -> i64 {
        0
    }
}

impl statrs::statistics::Max<i64> for CdfTable {
    fn max(&self) -> i64 {
        self.0.len() as i64 - 1
    }
}

impl DiscreteCDF<i64, f64> for CdfTable {
    fn cdf(&self, x: i64) -> f64 {
        self.0[usize::try_from(x).expect("a count in the table")]
    }
}

/// A distribution on `0..=n` given by its cdf and its sf, which need not
/// add up to 1 (as rounded ones need not).
struct CdfSfTable(&'static [f64], &'static [f64]);

impl statrs::statistics::Min<i64> for CdfSfTable {
    fn min(&self) -> i64 {
        0
    }
}

impl statrs::statistics::Max<i64> for CdfSfTable {
    fn max(&self) -> i64 {
        self.0.len() as i64 - 1
    }
}

impl DiscreteCDF<i64, f64> for CdfSfTable {
    fn cdf(&self, x: i64) -> f64 {
        self.0[usize::try_from(x).expect("a count in the table")]
    }

    fn sf(&self, x: i64) -> f64 {
        self.1[usize::try_from(x).expect("a count in the table")]
    }
}

/// The default `DiscreteCDF` methods of patch 0005 on made-up
/// distributions, for the behaviour no statrs distribution shows on the
/// reference data: the default `sf` is `1 - cdf`; where no count reaches
/// p the search returns `max` (and ends); the doubling bracket keeps the
/// search near the answer, so a rounded cdf that falls back below p far
/// above it (as statrs's did near the end of large supports) does not move
/// the answer; and above the median an answer that the sf confirms is
/// kept, even where the rounded sf is not monotone and a search on it
/// would end elsewhere.
/// The beta, F and t quantiles of patch 0006 off the grid: shapes to 1e6,
/// shapes and degrees of freedom below 0.1, p next to 1/2, the ends of the
/// support, infinite degrees of freedom, location and scale, and the
/// checked form. True values from mpmath (`reference`'s
/// `_mp_betaincinv_logit` at 40 digits, or a closed form).
#[test]
fn beta_t_f_quantiles_beyond_the_grid() {
    let dog = Watchdog::start("beta_t_f_quantiles_beyond_the_grid");
    let close = |got: f64, want: f64, what: &str| {
        assert!(
            (got - want).abs() <= 2e-13 * want.abs(),
            "{what}: got {got}, want {want}"
        );
    };
    for (a, b, p, want) in [
        (1e6, 1e6, 0.3, 0.4998145964039009),
        (1e6, 2.0, 1e-300, 0.9993029192110433),
        (2.0, 1e6, 1e-10, 1.4142195219633899e-11),
        (0.05, 0.05, 1e-5, 9.711823602720157e-95),
        // A root in the small-x region with p above the median, at a shape
        // near 1e-3, where ln(a B(a, b)) is divided by a (found by mutation
        // testing; the first version of the patch was off by 6.2e-13).
        (
            0.0010591896292698759,
            8.81807860149246,
            0.5009323021383764,
            2.428672393495198e-285,
        ),
    ] {
        let got = dog.time(|| beta_dist(a, b).inverse_cdf(p));
        close(got, want, &format!("Beta({a}, {b}) quantile at {p}"));
    }
    // At the median of a = b = 1e-3 the density is 0.002, so the quantile
    // moves by about 1000 times the relative change of the cdf: one ulp of
    // p moves it by about 1.1e-13 of itself, and the few ulps of error of
    // the cdf come back multiplied. 8 ulps of p is the bound here.
    let got = dog.time(|| beta_dist(1e-3, 1e-3).inverse_cdf(0.5));
    assert!(
        (got - 0.5).abs() <= 8.0 * 1.1e-13 * 0.5,
        "Beta(1e-3, 1e-3) median: got {got}"
    );
    // For b = 5 the root is in the small-x region, from the closed form.
    close(
        dog.time(|| beta_dist(1e-3, 5.0).inverse_cdf(0.9)),
        2.1779014876306478e-47,
        "Beta(1e-3, 5) quantile at 0.9",
    );
    for (d1, d2, p, want) in [
        (1e6, 1e6, 0.5, 1.0),
        (1e6, 3.0, 1e-50, 0.012749481021292688),
        (0.1, 0.1, 0.999, 1.0296727380014417e54),
        (3.0, 1e6, 1e-300, 8.059955740106158e-201),
        // z in the small-x region with p above the median, and 1 - z in it
        // with p below (found by mutation testing; the first version was
        // off by 2.7e-12 and 8.8e-13).
        (
            0.0016802167545463954,
            19.62300625914447,
            0.6906473046950432,
            3.2429112485878715e-189,
        ),
        (
            12.653512086855056,
            0.0013093580107575665,
            0.11226993368011906,
            1.0725191624761409e76,
        ),
    ] {
        let got = dog.time(|| fisher_snedecor(d1, d2).inverse_cdf(p));
        close(got, want, &format!("F({d1}, {d2}) quantile at {p}"));
    }
    // A subnormal F quantile from the logarithm of the odds (the first
    // version, through z / (1 - z) with z subnormal, was off by 1.4e-5).
    let got = dog.time(|| {
        fisher_snedecor(0.0018855408353318386, 1.773337895272595).inverse_cdf(0.5005777454117193)
    });
    assert!(
        (got - 1.9502739e-316).abs() <= 2.0 * 5e-324,
        "subnormal F quantile: got {got:e}"
    );
    for (df, p, want) in [
        (0.01, 0.1, -3.9604401371524467e68),
        (0.05, 0.4, -9.890410499368251),
        (3.0, 0.500000000000001, 2.718524451901454e-15),
        (1e7, 1e-300, -37.048368428741476),
        (2e5, 0.3, -0.5244013484697311),
        // Below 1e-2 degrees of freedom z underflows while 2 min(p, 1 - p)
        // is above 1/2: the first version gave -inf and 1.16e160 here.
        (
            0.0015559916019637766,
            0.2598664459444858,
            -9.052640990626305e180,
        ),
        (
            0.0013281501756338397,
            0.6950663932946086,
            9.182514786446222e159,
        ),
    ] {
        let got = dog.time(|| students_t(df).inverse_cdf(p));
        close(got, want, &format!("t({df}) quantile at {p}"));
    }
    // The ends of the support, and quantiles past the largest double.
    assert_eq!(
        beta_dist(2.0, 3.0).inverse_cdf(0.0).to_bits(),
        0.0_f64.to_bits()
    );
    assert_eq!(
        beta_dist(2.0, 3.0).inverse_cdf(1.0).to_bits(),
        1.0_f64.to_bits()
    );
    assert_eq!(
        fisher_snedecor(2.0, 3.0).inverse_cdf(0.0).to_bits(),
        0.0_f64.to_bits()
    );
    assert_eq!(
        fisher_snedecor(2.0, 3.0).inverse_cdf(1.0).to_bits(),
        f64::INFINITY.to_bits()
    );
    assert_eq!(
        students_t(0.5).inverse_cdf(0.0).to_bits(),
        f64::NEG_INFINITY.to_bits()
    );
    assert_eq!(
        students_t(0.5).inverse_cdf(1.0).to_bits(),
        f64::INFINITY.to_bits()
    );
    assert_eq!(
        students_t(0.5).inverse_cdf(1e-300).to_bits(),
        f64::NEG_INFINITY.to_bits()
    );
    assert_eq!(
        students_t(0.5).inverse_cdf(0.5).to_bits(),
        0.0_f64.to_bits()
    );
    // Infinite degrees of freedom: the normal quantile (statrs looped).
    let t = StudentsT::new(1.0, 2.0, f64::INFINITY).expect("valid parameters");
    close(
        dog.time(|| t.inverse_cdf(0.01)),
        1.0 - 2.0 * 2.326347874040841,
        "t(inf) quantile at 0.01",
    );
    // Location and scale: x = location + scale t.
    let t = StudentsT::new(-3.0, 0.5, 2.0).expect("valid parameters");
    close(
        t.inverse_cdf(0.9),
        -3.0 + 0.5 * 1.885618083164127,
        "scaled t at 0.9",
    );
    // The checked form.
    let beta = beta_dist(0.5, 0.5);
    let want = 0.20610737385376343; // sin^2(0.3 pi / 2)
    close(
        beta.try_inverse_cdf(0.3).expect("in range"),
        want,
        "Beta(1/2, 1/2) at 0.3",
    );
    assert!(beta.try_inverse_cdf(1.5).is_err());
    // Random stress points that the first version of the patch got wrong
    // (found by mutation testing; true values from mpmath at 50 digits).
    for (a, b, p, want) in [
        (
            0.09182445144302852,
            0.305831872386888,
            0.7204644234762714,
            0.2724632242241806,
        ),
        (
            0.07450726713761814,
            3.1968926950588608,
            0.9735058804327245,
            0.23995972320291847,
        ),
        // A small first shape with a large second one near p = 1.
        (
            0.003184109939958924,
            28486074.054839376,
            0.9999999999115581,
            5.147105772507991e-07,
        ),
    ] {
        let got = dog.time(|| beta_dist(a, b).inverse_cdf(p));
        close(got, want, &format!("Beta({a}, {b}) quantile at {p}"));
    }
    close(
        dog.time(|| {
            fisher_snedecor(0.515315902751106, 0.24431710671416418).inverse_cdf(0.49992473918523833)
        }),
        7.87265751512221,
        "F(0.515, 0.244) quantile near the median",
    );
    for (d1, d2, p) in [
        (
            0.16696906588928265,
            0.00106677916371285,
            0.36598291718845744,
        ),
        (585.9420087149803, 0.010330382694721267, 0.9999999999999218),
    ] {
        let got = dog.time(|| fisher_snedecor(d1, d2).inverse_cdf(p));
        assert_eq!(
            got.to_bits(),
            f64::INFINITY.to_bits(),
            "F({d1}, {d2}) quantile at {p} is past the largest double: got {got}"
        );
    }
    // NaN for an infinite shape (statrs looped). A NaN p fails the debug
    // assertion, so it is not checked here.
    assert!(beta::inv_beta_reg(f64::INFINITY, 1.0, 0.5).is_nan());
    assert!(beta::inv_beta_reg(1.0, f64::INFINITY, 0.5).is_nan());
    // Extreme shapes: true values from 1 - (1 - p)^(1 / b) for a = 1, and the
    // normal limit of ln(x / (1 - x)) with its skewness term for both shapes
    // large (below 1e-15 relative). The first version of the patch was off
    // by 1e4 times at (1e15, 1e35, 0.7) (x rounded to 1 put beta_reg in the
    // wrong tail) and by 7e-7 at (1e30, 1e120, 0.3).
    for (a, b, p, want) in [
        (1.0, 1e20, 0.7, 1.2039728043259358e-20),
        (1e15, 1e35, 0.7, 1.000000016583e-20),
        (1e15, 1e35, 0.3, 9.999999834169995e-21),
        (1e30, 1e120, 0.3, 9.999999999999996e-91),
        // Above 1e290 the root is below the smallest normal double and comes
        // from the gamma limit.
        (0.5, 1.7e308, 0.3, 4.3668194656631e-310),
        // a b overflows but a + b does not (the step limit for both shapes
        // above 1e292 must not be taken); true values from P(a, b x) = p.
        (20.0, 1e307, 0.3, 1.7435969663475472e-306),
        (20.0, 1e307, 0.7, 2.2082433326215003e-306),
    ] {
        let got = dog.time(|| beta::inv_beta_reg(a, b, p));
        close(got, want, &format!("inv_beta_reg({a}, {b}, {p})"));
    }
    assert_eq!(
        beta::inv_beta_reg(1.7e308, 0.5, 0.3).to_bits(),
        1.0_f64.to_bits()
    );
    assert_eq!(
        beta::inv_beta_reg(1e308, 1e308, 0.3).to_bits(),
        0.5_f64.to_bits()
    );
    // The continued fraction's terms overflowed to NaN with a shape above
    // about 1e154 (noted in part 76).
    assert_eq!(
        beta::beta_reg(1e160, 1e160, 0.4).to_bits(),
        0.0_f64.to_bits()
    );
    assert_eq!(
        beta::beta_reg(1e160, 1e160, 0.6).to_bits(),
        1.0_f64.to_bits()
    );
    // With b near the largest double, 2 b overflowed in the prefactor's
    // exponent and beta_reg was NaN (found by the tests added for mutation
    // testing); true values from the gamma limit P(a, b x), whose error here
    // is below 1e-300.
    for (a, b, x, want) in [
        (10.0, 1.7e308, 5e-308, 0.3470263419394746),
        (0.5, 1.7e308, 2e-308, 0.9908842127474917),
        (3.0, 1e308, 2e-308, 0.3233235838169365),
    ] {
        close(
            beta::beta_reg(a, b, x),
            want,
            &format!("beta_reg({a:e}, {b:e}, {x:e})"),
        );
    }
    // Huge degrees of freedom: the gamma limit and the normal limit. At
    // 1.7e308 one shape is above 1e290, where the root comes from the gamma
    // limit; the F quantile then needs the solver's log-odds.
    for (d1, d2, p, want) in [
        (1.7e308, 2.0, 0.3, 0.8305835450825373),
        (1.7e308, 2.0, 0.7, 2.8036732520571284),
        (2.0, 1.7e308, 0.3, 0.35667494393873234),
        (2.0, 1.7e308, 0.7, 1.203972804325936),
        (2e20, 2.0, 0.3, 0.8305835450825373),
        (2.0, 2e20, 0.7, 1.203972804325936),
        (1.0, 1e300, 1e-5, 1.5707963268771436e-10),
        (1e300, 1.0, 1.0 - 1e-5, 6366197723.400426),
    ] {
        let got = dog.time(|| fisher_snedecor(d1, d2).inverse_cdf(p));
        close(got, want, &format!("F({d1}, {d2}) quantile at {p}"));
    }
    close(
        dog.time(|| students_t(1e300).inverse_cdf(0.49999)),
        -2.5066282748960009e-5,
        "t(1e300) quantile at 0.49999",
    );
    // At 1.7e308 degrees of freedom 1 - z is about 4e-318, a subnormal with
    // about 20 bits, so |t| comes from the log-odds.
    close(
        dog.time(|| students_t(1.7e308).inverse_cdf(0.49999)),
        -2.5066282748960009e-5,
        "t(1.7e308) quantile at 0.49999",
    );
}

#[test]
fn default_discrete_methods() {
    let dog = Watchdog::start("default_discrete_methods");
    let d = CdfTable(&[0.25, 0.5, 1.0]);
    assert_eq!((d.sf(0), d.sf(1), d.sf(2)), (0.75, 0.5, 0.0));
    // cdf(max) = 0.45 < 0.48.
    let short = CdfTable(&[0.1, 0.2, 0.3, 0.4, 0.45]);
    assert_eq!(dog.time(|| short.inverse_cdf(0.48)), 4);
    // The cdf reaches 0.3 at 3 and falls below it again at 5 to 7.
    let dip = CdfTable(&[0.0, 0.1, 0.2, 0.3, 0.35, 0.1, 0.1, 0.1, 0.4]);
    assert_eq!(dog.time(|| dip.inverse_cdf(0.3)), 3);
    // The cdf gives 4 at p = 0.9; the sf confirms it (sf(4) <= 0.1 <
    // sf(3)), though it is also at most 0.1 at 1 and 2.
    let confirmed = CdfSfTable(
        &[0.1, 0.2, 0.3, 0.5, 0.95, 1.0],
        &[0.5, 0.05, 0.05, 0.5, 0.05, 0.0],
    );
    assert_eq!(dog.time(|| confirmed.inverse_cdf(0.9)), 4);
}

/// The binomial pmf (part 79) off the grid: each branch of Loader's form,
/// the far tail where one ulp of the log pmf is 1.1e-13 of the pmf, and,
/// where the patch changes nothing (p = 0, p = 1, k > n), statrs's answers.
#[test]
fn binomial_pmf_branches_and_far_tail() {
    use statrs::distribution::Binomial as UpBinomial;
    // (n, p, k, pmf, ln pmf), true values from mpmath at 50 digits
    // (reference/rsv_reference/functions.py `_mp_binom_logpmf`).
    let points: [(u64, f64, u64, f64, f64); 12] = [
        // The far tail: the log pmf is near -683 (3.4e-13 off without the
        // two-double sums).
        (
            112_956,
            0.0066092,
            1953,
            2.683711004635559e-297,
            -682.880572079304,
        ),
        // k = n with p < 1/2 (ln p) and p >= 1/2 (ln_1p(p - 1)), k = 0.
        (10, 0.3, 10, 5.9048999999999975e-06, -12.03972804325936),
        (
            100_000_000,
            0.9999999999,
            100_000_000,
            0.9900498329295021,
            -0.01000000082790371,
        ),
        (100_000_000_000_000_000, 1e-17, 0, 0.3678794411714423, -1.0),
        // x / (n p) overflows: the deviance from ln x - ln(n p).
        (1_000_000, 5e-324, 1, 4.940656e-318, -730.624561363417),
        // The Stirling remainder from the table (15) and the series (16).
        (31, 0.5, 15, 0.13994993409141898, -1.9664705339645583),
        (31, 0.5, 16, 0.13994993409141898, -1.9664705339645583),
        // |v| >= 1/2: the deviance as x ln(x / m) + m - x.
        (1000, 0.9, 1, 0.0, -2293.4801131377276),
        (100_000_000, 0.999, 99_999_000, 0.0, -94448.24056655444),
        // Near the mode with n p and n (1 - p) large, and p near 1.
        (
            1_000_000,
            0.3,
            299_000,
            8.04494106861928e-05,
            -9.427882009770949,
        ),
        (20, 0.999, 3, 1.1365834188600172e-48, -110.39605770230852),
        (
            1_000_000_000_000,
            0.25,
            249_999_000_000,
            6.401626929944358e-08,
            -16.564128578088262,
        ),
    ];
    for (n, p, k, pmf, ln_pmf) in points {
        let b = Binomial::new(p, n).unwrap();
        let got = b.pmf(k);
        assert!(
            (got - pmf).abs() <= 1e-13 * pmf,
            "Binomial({p}, {n}).pmf({k}) = {got:e}, want {pmf:e}"
        );
        let got = b.ln_pmf(k);
        assert!(
            (got - ln_pmf).abs() <= 4e-16 * ln_pmf.abs(),
            "Binomial({p}, {n}).ln_pmf({k}) = {got:e}, want {ln_pmf:e}"
        );
    }
    let same = |a: f64, b: f64| a.to_bits() == b.to_bits();
    // (p, n, whether p is 0 or 1)
    for (p, n, edge) in [
        (0.0, 5, true),
        (1.0, 5, true),
        (0.3, 5, false),
        (0.0, 0, true),
        (1.0, 0, true),
    ] {
        let (fix, up) = (Binomial::new(p, n).unwrap(), UpBinomial::new(p, n).unwrap());
        for k in [0, 1, 4, 5, 6, u64::MAX] {
            if edge || k > n {
                assert!(same(fix.pmf(k), up.pmf(k)), "Binomial({p}, {n}).pmf({k})");
                assert!(
                    same(fix.ln_pmf(k), up.ln_pmf(k)),
                    "Binomial({p}, {n}).ln_pmf({k})"
                );
            }
        }
    }
    for (p, k) in [
        (0.0, 0),
        (0.0, 1),
        (1.0, 1),
        (0.25, 0),
        (0.25, 1),
        (0.25, 2),
    ] {
        let (fix, up) = (
            bernoulli(p),
            statrs::distribution::Bernoulli::new(p).unwrap(),
        );
        let close = |a: f64, b: f64| same(a, b) || (a - b).abs() <= 1e-15 * b.abs();
        assert!(close(fix.pmf(k), up.pmf(k)), "Bernoulli({p}).pmf({k})");
        assert!(
            close(fix.ln_pmf(k), up.ln_pmf(k)),
            "Bernoulli({p}).ln_pmf({k})"
        );
    }
}

/// The low-order terms of the binomial pmf's two-double arithmetic (the
/// rounding errors of n p, of m + x and of the deviance's product, and the
/// last Stirling term) each change results by an ulp or more somewhere. These
/// points, found among 202,068 random and grid points, are where dropping or
/// flipping one of them costs the most against mpmath at 50 digits; the
/// unchanged code is exact (to the nearest double) for every log pmf here.
#[test]
fn binomial_pmf_low_order_terms() {
    // (n, p, k, pmf, ln pmf), true values from mpmath at 50 digits
    // (reference/rsv_reference/functions.py `_mp_binom_logpmf`).
    let points: [(u64, f64, u64, f64, f64); 11] = [
        // k = 0: n ln_1p(-p) rounds to -1/2 and its error (lo) is negative,
        // so hi - lo would be the double above -1/2.
        (182, 0.002743482501820098, 0, 0.6065306597126334, -0.5),
        // The last term of the Stirling series (k = 16 to 23).
        (
            23,
            0.37873286353987323,
            7,
            0.13496754121317103,
            -2.0027209649109388,
        ),
        // The error of m + x in the deviance (n p's low part enters there).
        (
            2017,
            0.9087732253031646,
            1571,
            1.1864958366489858e-68,
            -156.40478203564228,
        ),
        (
            198_786,
            0.998053,
            197_633,
            2.9554202270966184e-217,
            -498.5773243301292,
        ),
        (
            4_593_061,
            0.99997,
            4_592_659,
            1.2839163305123787e-74,
            -170.14138184156718,
        ),
        (
            40_054,
            0.03649744870906535,
            2889,
            2.5049552640891827e-249,
            -572.4254172797871,
        ),
        // The error of d / (m + x) in the series.
        (
            6_236_343_620,
            0.023110669429228348,
            143_828_567,
            8.408508256672108e-142,
            -324.83783912423075,
        ),
        (
            3_537_783_966,
            0.99996,
            3_537_656_133,
            1.631396666861775e-300,
            -690.2860913994467,
        ),
        // The low part of n - k - n (1 - p), and the error of x ln(x / m).
        (
            351_333_462,
            0.999966,
            351_317_349,
            1.3938654980332673e-287,
            -660.5098408679542,
        ),
        (
            1367,
            0.22700842863660742,
            947,
            6.331113042959318e-293,
            -672.8119561903861,
        ),
        (
            157_952_390_023,
            1.07889e-09,
            567,
            2.7561695808871157e-126,
            -289.1118798344648,
        ),
    ];
    for (n, p, k, pmf, ln_pmf) in points {
        let b = Binomial::new(p, n).unwrap();
        let got = b.pmf(k);
        assert!(
            (got - pmf).abs() <= 5e-14 * pmf,
            "Binomial({p}, {n}).pmf({k}) = {got:e}, want {pmf:e}"
        );
        let got = b.ln_pmf(k);
        assert!(
            (got - ln_pmf).abs() <= 5e-17 * ln_pmf.abs(),
            "Binomial({p}, {n}).ln_pmf({k}) = {got:e}, want {ln_pmf:e}"
        );
    }
}

/// The complete beta function and its logarithm (patch 0002) beyond the
/// reference grid: next to the zero of ln B at (1, 1) on both sides, both
/// arguments large (where the rounding error of a + b counts, up to
/// 5.7e-14, and has to enter with the right sign), a tiny argument with a huge
/// one, results that are subnormal, and arguments whose sum overflows. True
/// values from the reference generator's `_mp_betaln` (mpmath at 50 digits),
/// both orders of the arguments.
#[test]
fn complete_beta_beyond_the_grid() {
    let dog = Watchdog::start("complete_beta_beyond_the_grid");
    let close = |got: f64, want: f64, bound: f64| {
        got.to_bits() == want.to_bits() || (got / want - 1.0).abs() <= bound
    };
    for (a, b, want, bound) in [
        (1.0, 1.0000000001, -1.000000082690371e-10, 4e-16),
        (1.125, 0.90625, -0.011852701550434119, 4e-16),
        (0.875, 1.1875, -0.023470407290542354, 4e-16),
        (1.25, 0.75, 0.1050091150094822, 4e-16),
        (1.25, 1.25, -0.4812265433165455, 4e-16),
        (0.9999, 1.0002, -0.0000999621040556413, 4e-16),
        (0.8, 1.1, 0.14117151306308107, 4e-16),
        (0.75, 9.5, -1.4754092992474824, 2e-15),
        (0.5625, 8.6875, -0.7432828555915901, 8e-15),
        (520.0, 560.0, -749.7373990191131, 4e-16),
        (550.0, 1e4, -2162.2963409259014, 4e-16),
        (0.6, f64::MAX, -425.47139387796116, 4e-16),
        (1.0, f64::MAX, -709.782712893384, 4e-16),
        (1e300, f64::MAX, -2.0007184997951635e301, 4e-16),
        (1.0, f64::INFINITY, f64::NEG_INFINITY, 0.0),
        (0.25, f64::INFINITY, f64::NEG_INFINITY, 0.0),
        (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, 0.0),
    ] {
        for (a, b) in [(a, b), (b, a)] {
            let got = dog.time(|| beta::ln_beta(a, b));
            assert!(
                close(got, want, bound),
                "ln_beta({a}, {b}) = {got:e}, not {want:e}"
            );
        }
    }
    for (a, b, want) in [
        (
            478.1384517816433,
            345.78371989444537,
            7.238203661303386e-245,
        ),
        (
            518.8022495604989,
            416.7164381422552,
            1.0517971418128001e-280,
        ),
        (
            259.2162394219399,
            485.59896197859706,
            1.7948624261546416e-210,
        ),
        (
            340.2678829223271,
            222.01429398522322,
            3.253387552498244e-165,
        ),
        (4e-301, 1e73, 2.5e300),
        (2e-17, 1e308, 49999999999999286.65),
        (17.3, 1e17, 3.8642184906590298e-281),
        (1.02, 1e300, 9.888442032639011e-307),
        (1e20, 1.3e20, 0.0),
        (1e300, f64::MAX, 0.0),
        (1.0, f64::INFINITY, 0.0),
        (3e-309, 1e-308, f64::INFINITY),
    ] {
        for (a, b) in [(a, b), (b, a)] {
            let got = dog.time(|| beta::beta(a, b));
            assert!(
                close(got, want, 1e-15),
                "beta({a}, {b}) = {got:e}, not {want:e}"
            );
        }
    }
    // Subnormal: judged by the distance in units of the last place.
    for (a, b, want) in [
        (500.0, 560.0, 6.829e-320_f64),
        (511.5, 511.5, 1.74422570019466e-309),
        (1.0, 1e308, 1e-308),
    ] {
        let got = beta::beta(a, b);
        assert!(
            got.to_bits().abs_diff(want.to_bits()) <= 1,
            "beta({a}, {b}) = {got:e}, not {want:e}"
        );
    }
    for (a, b) in [(f64::NAN, 1.0), (1.0, f64::NAN), (f64::INFINITY, f64::NAN)] {
        assert!(beta::beta(a, b).is_nan() && beta::ln_beta(a, b).is_nan());
    }
}

/// `binomial` (patch 0002) against exact integers (Python's `math.comb`):
/// equal below 2^53, within 4e-15 above, on both sides of the switch from
/// integers to the beta function, for k close to n (a loop over k would
/// never end) and at the edge of overflow.
#[test]
fn binomial_beyond_the_grid() {
    let dog = Watchdog::start("binomial_beyond_the_grid");
    let e18 = 1_000_000_000_000_000_000;
    // Pascal's rule in integers, for every coefficient below 2^53 up to n = 100.
    let mut row = vec![1_u64];
    for n in 1..=100_u64 {
        let inner = row.windows(2).map(|w| w[0].saturating_add(w[1]));
        row = std::iter::once(1).chain(inner).chain([1]).collect();
        for (k, &c) in (0..).zip(&row) {
            if c < 1 << 53 {
                #[expect(clippy::cast_precision_loss, reason = "below 2^53")]
                let want = c as f64;
                let got = dog.time(|| factorial::binomial(n, k));
                assert_eq!(got.to_bits(), want.to_bits(), "C({n}, {k})");
            }
        }
    }
    for (n, k, want) in [
        (3, 4, 0.0),
        (0, u64::MAX, 0.0),
        (1000, 5, 8250291250200.0),
        (1 << 53, (1 << 53) - 1, 9007199254740992.0),
        (e18, e18 - 1, 1e18),
        (e18, e18, 1.0),
        (u64::MAX, u64::MAX, 1.0),
        (1030, 515, f64::INFINITY),
        (u64::MAX, u64::MAX / 2, f64::INFINITY),
        (u64::MAX, u64::MAX / 3, f64::INFINITY),
    ] {
        let got = dog.time(|| factorial::binomial(n, k));
        assert_eq!(got.to_bits(), f64::to_bits(want), "C({n}, {k}) = {got:e}");
    }
    for (n, k, want) in [
        (57, 28, 1.503363324977052e16),
        (67, 33, 1.4226520737620287e19),
        (100, 50, 1.008913445455642e29),
        (170, 85, 9.144841845131556e49),
        (1_000_000_000_000_000, 3, 1.6666666666666617e44),
        (u64::MAX, 2, 1.7014118346046923e38),
        (e18 / 2, 17, 2.144971660114685e286),
        (1029, 514, 1.429820686498904e308),
    ] {
        for k in [k, n - k] {
            let got = dog.time(|| factorial::binomial(n, k));
            assert!(
                (got / want - 1.0).abs() <= 4e-15,
                "C({n}, {k}) = {got:e}, not {want:e}"
            );
        }
    }
}

/// The small faults of patch 0002: subnormal arguments of `ln_gamma`,
/// subnormal results of `logistic`, and `logit` one ulp from 1/2. True values
/// from mpmath at 50 digits.
#[test]
fn ln_gamma_logistic_logit_beyond_the_grid() {
    for (got, want) in [
        (gamma::ln_gamma(5e-324), 744.4400719213812),
        (gamma::ln_gamma(1e-320), 736.8272408909739),
        (gamma::ln_gamma(1e-310), 713.8013788281542),
        (logistic::logistic(-705.5), 4.029424449153154e-307),
        (logistic::logistic(-709.8), 5.467348342354229e-309),
        (logistic::logistic(-720.0), 2.03223080242e-313),
        (logistic::logistic(-745.0), 5e-324),
        (logistic::logistic(-746.0), 0.0),
        (logistic::logit(0.49999999999999994), -2.220446049250313e-16),
        (logistic::logit(0.5000000000000001), 4.440892098500626e-16),
        (logistic::logit(0.500000000001), 3.999911513119514e-12),
    ] {
        assert!(
            got.to_bits().abs_diff(f64::to_bits(want)) <= 1,
            "{got:e}, not {want:e}"
        );
    }
}

/// The densities (patch 0003) beyond the reference grid: other rates, locations
/// and scales, parameters from 5e-324 to 1e308, results that are subnormal,
/// factors and exponents that underflow or overflow alone, and shapes above
/// 2^53, where the shape less 1 is no `f64`. Chosen so that every rounding error the
/// code puts back shows in one of them. True values from the routes of
/// `gamma_pdf`, `t_pdf` and `beta_pdf` (mpmath at 60 digits and more), density and
/// logarithm.
#[test]
fn densities_beyond_the_grid() {
    let dog = Watchdog::start("densities_beyond_the_grid");
    let check = |label: String, density: &dyn Fn() -> (f64, f64), pdf: f64, ln_pdf: f64| {
        let (p, l) = dog.time(density);
        // Relative to the smallest normal double below it (conventions.md).
        let error = (p - pdf).abs() / pdf.max(f64::MIN_POSITIVE);
        assert!(error <= 4e-15, "{label}: pdf {p:e}, not {pdf:e}");
        assert!(
            (l - ln_pdf).abs() <= 1.2e-15 * ln_pdf.abs(),
            "{label}: ln_pdf {l:e}, not {ln_pdf:e}"
        );
    };
    for (shape, rate, x, pdf, ln_pdf) in [
        (
            0.14610211165470505,
            1.0,
            1.64e-321,
            1.2937537442502716e+273,
            628.8632782595083,
        ),
        (
            0.8468315598505843,
            1.0,
            2.465668820811677e-191,
            1.4049630542793078e+29,
            67.11497870338067,
        ),
        (
            1.075625038388861,
            1.837075850037501e-30,
            4.6568349363290396e-281,
            6.795567979618945e-54,
            -122.42332438969241,
        ),
        (
            1.3220516225598777,
            1.400173550284378e-98,
            2.599421591804032e-283,
            4.717204469411427e-221,
            -507.3200892009796,
        ),
        (
            0.09870587349591016,
            1.0,
            4.50012387277e-313,
            3.4046922000212563e+280,
            645.9489805773787,
        ),
        (
            0.7310921460500286,
            3.806380289090956,
            61.39018033634008,
            2.3050649669986055e-102,
            -234.0285706240924,
        ),
        (
            9.65035075475699e+307,
            0.5,
            9.65035075475699e+307,
            0.0,
            -1.8639380396958526e+307,
        ),
        (
            9.475365119703656e+307,
            0.5,
            9.475365119703656e+307,
            0.0,
            -1.8301400576468097e+307,
        ),
        (3e-200, 2e-200, 1e-150, 3e-50, -114.03064236103417),
        (
            0.0641260985248314,
            55.2029612691005,
            9.116311095949102,
            3.0030715139599823e-221,
            -507.77166994879394,
        ),
        (
            8.147142815651301e-157,
            6.396244180254098e-291,
            9.300932387944116e-79,
            8.759490420779363e-79,
            -179.7340846144172,
        ),
        (
            1.0,
            1e+200,
            8e-198,
            3.6678745841780325e-148,
            -339.4829814011908,
        ),
        (
            1.47563677568498e+271,
            3.279891761581528e+69,
            7.503024935514606e+237,
            0.0,
            -2.460910967293513e+307,
        ),
        (
            1.0,
            1.5,
            2.043065085821226,
            0.07000892671077574,
            -2.659132520623675,
        ),
    ] {
        let d = Gamma::new(shape, rate).expect("valid parameters");
        let label = format!("Gamma({shape:e}, {rate:e}) at {x:e}");
        check(label, &|| (d.pdf(x), d.ln_pdf(x)), pdf, ln_pdf);
    }
    for (freedom, location, scale, x, pdf, ln_pdf) in [
        (
            2.7248708789156355e+17,
            0.0,
            1.0,
            -37.55885483082089,
            1.8981826237973136e-307,
            -706.2527266345418,
        ),
        (
            1.1851286649254658,
            0.0,
            1.0061057264947542e-208,
            1.4383056273187975e+34,
            2.87e-322,
            -740.387110561232,
        ),
        (
            236900.4828414306,
            -3.7254361080325236,
            0.3835706113529796,
            5.321986595630406,
            2.2144471301956914e-121,
            -277.8177934825588,
        ),
        (
            7.069306689002327e-175,
            0.0,
            1.0,
            6.7574947498347125e+199,
            0.0,
            -861.8148617712526,
        ),
        (
            110.23242030924641,
            -6.945389959238039,
            0.0016903479123976904,
            -21.293069356366402,
            8.84e-322,
            -739.2521601801691,
        ),
        (
            2.5e-323,
            0.0,
            1.0,
            2.613760399007349e-08,
            4.72562106e-316,
            -726.0638903958852,
        ),
        (
            9686153678042950.0,
            0.0,
            1.0,
            -13.67701354803561,
            9.576245222624851e-42,
            -94.4492883297786,
        ),
        (1e+300, 0.0, 1.0, 1e+155, 0.0, -1.151292546502023e+301),
        (
            78.96540534832229,
            0.0,
            1.0,
            9.34307605648462,
            4.6908461331615224e-14,
            -30.690578323542816,
        ),
        (
            79.04106970849844,
            0.0,
            1.0,
            8.855786187131848,
            4.1689642247985586e-13,
            -28.505938591303604,
        ),
        (
            4.106287948761321,
            0.0,
            9e-322,
            1.324506887627548e-13,
            0.0,
            -2881.47449601053,
        ),
    ] {
        let d = StudentsT::new(location, scale, freedom).expect("valid parameters");
        let label = format!("StudentsT({location:e}, {scale:e}, {freedom:e}) at {x:e}");
        check(label, &|| (d.pdf(x), d.ln_pdf(x)), pdf, ln_pdf);
    }
    for (a, b, x, pdf, ln_pdf) in [
        (
            1.0709691864971793e+18,
            6027185198113999.0,
            0.9944037071365619,
            2.9292000241347894e-123,
            -282.1432370818235,
        ),
        (
            2.4380087243455024e+17,
            5753194497891483.0,
            0.976946091603061,
            3.483504904774161e-162,
            -371.7707461215466,
        ),
        (
            0.3023452714125567,
            3.8543222765872947e+21,
            1.2904251723550625e-25,
            2.61795466084404e+23,
            53.921850487959404,
        ),
        (
            0.016264110108702032,
            2.6550164469806227e+26,
            1.1701500063449334e-30,
            1.2296676077604124e+28,
            64.67912649910369,
        ),
        (
            1.3741053776974446,
            1078.009769419693,
            0.47404297898308995,
            3.612228501575621e-297,
            -682.5834477238905,
        ),
        (
            8.891090854670244,
            0.0017885967306912568,
            0.9999999999999986,
            1171426448181.0627,
            27.78924330861344,
        ),
        (
            3608488.254547955,
            4804209.547097683,
            0.4323461955880379,
            4.215598918277365e-84,
            -191.97835613802215,
        ),
        (1.0, 1.0, 0.3, 1.0, 0.0),
        (
            5.3827952184e-314,
            1.7e-322,
            0.44912661035962254,
            6.77e-322,
            -739.5170106727796,
        ),
        (
            8.8e-322,
            0.7883723062644089,
            0.10793018379837538,
            8.35e-321,
            -737.0078474787113,
        ),
        (
            0.461487135835712,
            7.945471927869662,
            0.9999996049712224,
            4.477962116311901e-45,
            -102.11716112654842,
        ),
        (
            0.07755329911329087,
            2355781234.369788,
            6.322471061353257e-184,
            4.219177443998103e+168,
            388.27393581356466,
        ),
        (
            3.509715664251268,
            0.3524044569622434,
            0.9999999999998903,
            147170667.47684038,
            18.80710347454375,
        ),
        (
            2.1187012046824963e+214,
            6138.03170079707,
            0.4241762134415158,
            0.0,
            -1.8170115271141217e+214,
        ),
        (
            1.870066267004712e+233,
            2558914.218185033,
            0.27546618684534563,
            0.0,
            -2.411058469882624e+233,
        ),
    ] {
        let d = beta_dist(a, b);
        let label = format!("Beta({a:e}, {b:e}) at {x:e}");
        check(label, &|| (d.pdf(x), d.ln_pdf(x)), pdf, ln_pdf);
    }
    // The logarithms of the distributions that call `Gamma`.
    for (got, want) in [
        (chi_squared(25.0).ln_pdf(1500.0), -646.5961196219437),
        (erlang(3.0).ln_pdf(2.0), -1.3068528194400546),
    ] {
        assert!(
            f64::abs(got - want) <= 1.2e-15 * f64::abs(want),
            "{got:e}, not {want:e}"
        );
    }
}

/// The densities (patch 0003) at and outside the ends of the support, and for
/// infinite and NaN arguments: exact, and never a NaN where there is a limit.
#[test]
fn densities_at_the_ends() {
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    let gamma = |shape, rate, x| {
        let d = Gamma::new(shape, rate).expect("valid parameters");
        (d.pdf(x), d.ln_pdf(x))
    };
    let t = |freedom, location, x| {
        let d = StudentsT::new(location, 1.0, freedom).expect("valid parameters");
        (d.pdf(x), d.ln_pdf(x))
    };
    let beta = |a, b, x| {
        let d = beta_dist(a, b);
        (d.pdf(x), d.ln_pdf(x))
    };
    for (label, got, want) in [
        ("gamma below 0", gamma(2.0, 3.0, -1.0), (0.0, -inf)),
        ("gamma at -inf", gamma(2.0, 3.0, -inf), (0.0, -inf)),
        ("gamma at 0, a < 1", gamma(0.5, 3.0, 0.0), (inf, inf)),
        ("gamma at 0, a = 1", gamma(1.0, 1.0, 0.0), (1.0, 0.0)),
        (
            "gamma at -0, a = 1",
            gamma(1.0, 2.0, -0.0),
            (2.0, 2f64.ln()),
        ),
        ("gamma at 0, a > 1", gamma(1.5, 3.0, 0.0), (0.0, -inf)),
        ("gamma at inf", gamma(0.5, 3.0, inf), (0.0, -inf)),
        ("gamma, rate x = inf", gamma(1.0, 1e10, 1e300), (0.0, -inf)),
        ("gamma, a = inf", gamma(inf, 1.0, 1.0), (nan, nan)),
        ("gamma, rate = inf", gamma(2.0, inf, 1.0), (nan, nan)),
        ("gamma at NaN", gamma(2.0, 1.0, nan), (nan, nan)),
        ("t at inf", t(5.0, 0.0, inf), (0.0, -inf)),
        ("t at -inf", t(inf, 0.0, -inf), (0.0, -inf)),
        ("t at NaN", t(5.0, 0.0, nan), (nan, nan)),
        ("t, location = -inf", t(5.0, -inf, 1.0), (0.0, -inf)),
        // The logarithm is finite, but x - location is not.
        ("t, x - location = inf", t(5.0, -1e308, 1e308), (0.0, -inf)),
        ("beta below 0", beta(2.0, 3.0, -1.0), (0.0, -inf)),
        ("beta above 1", beta(2.0, 3.0, 2.0), (0.0, -inf)),
        ("beta at NaN", beta(2.0, 3.0, nan), (0.0, -inf)),
        ("beta at 0, a < 1", beta(0.5, 3.0, 0.0), (inf, inf)),
        ("beta at 0, a = 1", beta(1.0, 3.0, 0.0), (3.0, 3f64.ln())),
        ("beta at 0, a > 1", beta(2.0, 0.5, 0.0), (0.0, -inf)),
        ("beta at 1, b < 1", beta(3.0, 0.5, 1.0), (inf, inf)),
        ("beta at 1, b = 1", beta(3.0, 1.0, 1.0), (3.0, 3f64.ln())),
        ("beta at 1, b > 1", beta(0.5, 2.0, 1.0), (0.0, -inf)),
        ("beta, a = b = 1", beta(1.0, 1.0, 0.0), (1.0, 0.0)),
        ("beta, a + b = inf", beta(1e308, 1e308, 0.5), (nan, nan)),
    ] {
        let same = |g: f64, w: f64| g.to_bits() == w.to_bits() || (g.is_nan() && w.is_nan());
        assert!(
            same(got.0, want.0) && same(got.1, want.1),
            "{label}: {got:?}, not {want:?}"
        );
    }
    // Infinite degrees of freedom: the normal density.
    let d = StudentsT::new(0.25, 2.0, f64::INFINITY).expect("valid parameters");
    for x in [-3.0_f64, 0.0, 1.5] {
        let z = (x - 0.25) / 2.0;
        let want = (-0.5 * z * z).exp() / (8.0 * std::f64::consts::PI).sqrt();
        assert!(
            (d.pdf(x) / want - 1.0).abs() <= 4e-16,
            "normal density at {x}"
        );
        assert!((d.ln_pdf(x) - want.ln()).abs() <= 1e-15, "normal at {x}");
    }
}

/// `got` within the relative error `tolerance` of `want`, or equal to it (0, infinity).
fn assert_close(label: &str, got: f64, want: f64, tolerance: f64) {
    assert!(
        got.to_bits() == want.to_bits() || (got - want).abs() <= tolerance * want.abs(),
        "{label}: {got:e}, not {want:e}"
    );
}

/// The online skewness (patch 0004) beyond the reference grid. True values from the route of
/// `skew` (exact moments, mpmath at 60 digits).
#[test]
fn online_skewness_beyond_the_grid() {
    let check = |label: &str, x: &[f64], want: f64| {
        let got = online(x).skewness().expect("n >= 2");
        assert_close(label, got, want, 4e-16);
    };
    // The range is above the largest double, or subnormal.
    check(
        "range",
        &[-1.7e308, 1.7e308, 1.6e308],
        -0.704_982_274_339_026_3,
    );
    check(
        "subnormal",
        &[0.0, 5e-324, 3.5e-323],
        0.652_012_117_044_046_3,
    );
    // One value far larger than the others, first or last, and values that grow until the
    // sums have to be scaled again, some of them only a little above the limit of 2^200.
    let far = 1.154_700_538_379_251_5;
    check("far first", &[1e200, 1.0, 2.0, 4.0], far);
    check("far last", &[1.0, 2.0, 4.0, 1e200], far);
    check("far below", &[-1e200, 1.0, 2.0, 4.0], -far);
    let growing: Vec<f64> = (0..12)
        .map(|i| (-1.0_f64).powi(i) * 2.0_f64.powi(61 * i))
        .collect();
    check("growing", &growing, -3.015_113_445_777_636);
    // Values that shrink: the sums keep the scale of the largest one. Scaling them again for a
    // smaller value, here by 2^190 each time, would overflow the sum of cubes.
    let shrinking = [570, 380, 190].map(|e| 2.0_f64.powi(e));
    check(
        "shrinking",
        &[0.0, shrinking[0], shrinking[1], shrinking[2], 1.0],
        1.5,
    );
    let p = |e: f64| 1024.0 * 2.0_f64.powf(e);
    check(
        "around 2^200",
        &[0.0, p(0.0), -p(1.0), p(199.0), p(201.0), -p(200.5)],
        0.324_746_785_214_444_2,
    );
    // The first of 1,001 values is an outlier of either sign, 32 standard deviations from the mean,
    // and no deviation from it is a double: nearly all digits of the sums cancel.
    for (sign, want) in [(1.0, 31.591_153_429_006_84), (-1.0, -31.591_153_429_008_42)] {
        let mut x = vec![sign * (1e5 + 0.1)];
        x.extend((1..=1000).map(|i| 0.1 + (f64::from((7919 * i) % 1000) - 500.0) / 1000.0));
        check("outlier first", &x, want);
    }
    // Exactly 0, and undefined. Without the case for two values, the last two pairs give 5e-32.
    for x in [
        &[-2.0, -1.0, 0.0, 1.0, 2.0][..],
        &[-0.1, 0.3],
        &[0.3, -0.1],
        &[-0.001_865_779_347_283_544_5, 0.243_087_688_472_950_37],
        &[-247.486_670_534_379_02, 0.915_290_297_401_141_9],
    ] {
        let got = online(x).skewness().expect("n >= 2");
        assert!(got == 0.0, "{x:?}: {got:e}");
    }
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for x in [
        &[0.1, 0.1][..],
        &[0.1; 10],
        &[1.0, nan],
        &[nan, 1.0, 2.0],
        &[1.0, 2.0, nan],
        &[1.0, 2.0, inf],
        &[-inf, 1.0, 2.0],
    ] {
        let got = online(x).skewness().expect("n >= 2");
        assert!(got.is_nan(), "{x:?}: {got:e}");
    }
    assert_eq!(online(&[]).skewness(), None);
    assert_eq!(online(&[1.0]).skewness(), None);
}

/// The mean and the variance of the online moments are the code of statrs, bit for bit.
#[test]
fn online_mean_and_variance_unchanged() {
    use statrs::statistics::OnlineSkewness as Upstream;
    for x in [
        &[][..],
        &[3.0],
        &[0.1, 0.2],
        &[2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0],
        &[1e8, 1e8 + 0.25, -7.5, 1e-200, 3.0],
        &[1e200, -1e200, 5.0],
    ] {
        let (new, old) = (
            online(x),
            x.iter().copied().fold(Upstream::default(), Upstream::push),
        );
        assert_eq!(new.count, old.count);
        assert_eq!(new.mean().map(f64::to_bits), old.mean().map(f64::to_bits));
        assert_eq!(
            new.variance().map(f64::to_bits),
            old.variance().map(f64::to_bits)
        );
    }
}

/// The geometric mean (patch 0004) of equal values is that value, for any number of them; and
/// the answers for 0, infinity, negative values, NaN and no data are statrs's.
#[test]
fn geometric_mean_beyond_the_grid() {
    for v in [3.0, 1e300, 1e-300, 5e-324, f64::MAX] {
        assert_close("equal values", vec![v; 200_000].geometric_mean(), v, 1e-13);
    }
    // The errors of the sum are many times larger than one in the last place here.
    let x: Vec<f64> = (0..100_000)
        .map(|i| if i % 2 == 0 { 3e300 } else { 1e-3 })
        .collect();
    assert_close(
        "two values",
        x.geometric_mean(),
        5.477_225_575_051_66e148,
        8e-14,
    );
    for x in [
        &[][..],
        &[0.0, 3.0, 2.0],
        &[3.0, f64::INFINITY],
        &[0.0, f64::INFINITY],
        &[3.0, -1.0],
        &[f64::NAN, 1.0],
    ] {
        let (new, old) = (
            x.geometric_mean(),
            statrs::statistics::Statistics::geometric_mean(x),
        );
        assert!(
            new.to_bits() == old.to_bits() || (new.is_nan() && old.is_nan()),
            "{x:?}: {new:e}, not {old:e}"
        );
    }
}

/// The variance and the standard deviation of Student's t (patch 0004) over the whole range of
/// `f64`; the standard deviation exists where the variance overflows or underflows.
#[test]
fn students_t_variance_beyond_the_grid() {
    let inf = f64::INFINITY;
    for (scale, freedom, variance, std_dev) in [
        (1.0, 5.0, 1.666_666_666_666_666_7, 1.290_994_448_735_805_6),
        (
            1e150,
            1e10,
            1.000_000_000_199_999_8e300,
            1.000_000_000_1e150,
        ),
        (1e150, 1e20, 1e300, 1e150),
        (1e150, f64::MAX, 1e300, 1e150),
        (1e200, 5.0, inf, 1.290_994_448_735_805_6e200),
        (1e200, inf, inf, 1e200),
        (3.0, inf, 9.0, 3.0),
        (1e-200, 5.0, 0.0, 1.290_994_448_735_805_7e-200),
    ] {
        let d = StudentsT::new(0.0, scale, freedom).expect("valid parameters");
        let label = format!("StudentsT(0, {scale:e}, {freedom:e})");
        assert_close(&label, d.variance().expect("df > 2"), variance, 4e-16);
        assert_close(&label, d.std_dev().expect("df > 2"), std_dev, 4e-16);
    }
    for freedom in [0.5, 2.0] {
        let d = StudentsT::new(0.0, 1.0, freedom).expect("valid parameters");
        assert_eq!((d.variance(), d.std_dev()), (None, None));
    }
}

/// The probabilities of part 126 beyond the reference grid: the findings' own examples, parameters
/// that are no powers of two, and every branch. True values from the datasets' routes (mpmath
/// at 60 digits); each row ends with the relative error allowed, about twice the one found.
#[test]
fn continuous_probabilities_beyond_the_grid() {
    const BIG: f64 = 8.98846567431158e307; // 2^1023
    const TINY: f64 = 3.054936363499605e-151; // 2^-500
    const HUGE: f64 = 3.273390607896142e150; // 2^500
    for (a, x, cdf, sf, tolerance) in [
        (1.0, 1e-20, 1e-20, 1.0, 4e-16),
        (1.0, 1e-10, 9.999999999500001e-11, 0.9999999999, 4e-16),
        (0.3, 1e-05, 2.9999955000045e-06, 0.9999970000045, 4e-16),
        (1e-200, 1e190, 9.999999999500001e-11, 0.9999999999, 4e-16),
        (4.0, 150.0, 1.0, 2.6503965530043108e-261, 4e-16),
    ] {
        let d = Exp::new(a).expect("valid parameters");
        let label = format!("Exp({a:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, x, cdf, sf, tolerance) in [
        (
            3.5,
            TINY,
            TINY,
            0.6321205588285577,
            0.36787944117144233,
            4e-16,
        ),
        (
            3.5,
            HUGE,
            HUGE,
            0.6321205588285577,
            0.36787944117144233,
            4e-16,
        ),
        (
            2.1,
            HUGE,
            HUGE,
            0.6321205588285577,
            0.36787944117144233,
            4e-16,
        ),
        (
            2.0,
            TINY,
            3.0549363634996048e-161,
            1.0000000000000001e-20,
            1.0,
            4e-16,
        ),
        (
            2.1,
            TINY,
            6.955155764017214e-150,
            1.0,
            2.0061323053314493e-308,
            8e-14,
        ),
        (
            100.0,
            0.0009765625,
            9.765625e-05,
            1.0000000000000056e-100,
            1.0,
            4e-16,
        ),
        (300.0, 0.3, 0.3063, 1.0, 2.7042765004645683e-222, 4e-14),
        (0.005, 1e-200, 1e200, 1.0, 3.7200759760208003e-44, 7e-14),
        (
            0.01,
            1e200,
            1e-200,
            9.999500016666248e-05,
            0.9999000049998333,
            4e-16,
        ),
        (
            150.0,
            1.6e-315,
            1.66e-315,
            1.0,
            2.277282892795206e-109,
            2e-14,
        ),
        (
            300.0,
            0.3,
            0.29,
            3.828376488866306e-05,
            0.9999617162351113,
            6e-16,
        ),
        (411.0, 1.7, 1.1, 1.9855778231418806e-78, 1.0, 6e-16),
    ] {
        let d = Weibull::new(a, b).expect("valid parameters");
        let label = format!("Weibull({a:?}, {b:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, x, cdf, sf, tolerance) in [
        (
            1.0,
            0.03125,
            1.0000000000000002,
            6.9388939039072276e-18,
            1.0,
            4e-16,
        ),
        (
            1.0,
            1.0,
            1.0000000001,
            1.000000082640371e-10,
            0.9999999999,
            4e-16,
        ),
        (
            1.0,
            100.0,
            1.00001,
            0.000999495171662341,
            0.9990005048283377,
            4e-16,
        ),
        (
            0.3,
            100.0,
            0.3003,
            0.09511736910223066,
            0.9048826308977693,
            4e-16,
        ),
        (
            TINY,
            0.03125,
            4.149515568880993e180,
            0.9999999999551158,
            4.488424239121205e-11,
            4e-16,
        ),
        (
            TINY,
            0.5,
            1.0715086071862673e301,
            1.0,
            1.688508503057271e-226,
            9e-16,
        ),
        (1e-20, 0.5, 1e300, 1.0, 1e-160, 2e-15),
        (0.7, 3000.0, 0.8, 1.0, 1.0572046555466261e-174, 4e-16),
        (
            1.0,
            0.01,
            1.0072,
            7.173946408157429e-05,
            0.9999282605359184,
            4e-16,
        ),
    ] {
        let d = Pareto::new(a, b).expect("valid parameters");
        let label = format!("Pareto({a:?}, {b:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, x, cdf, sf, tolerance) in [
        (
            -BIG,
            BIG,
            BIG,
            0.8734230184931167,
            0.12657698150688335,
            4e-16,
        ),
        (0.0, 0.001, -0.0065, 1.3572476073253937e-289, 1.0, 6e-14),
        (0.3, 0.007, 0.2549, 1.5017598638153337e-273, 1.0, 3e-15),
        (0.0, 1.0, 40.0, 1.0, 4.248354255291589e-18, 4e-16),
        (0.7, 2.3, 1.1, 0.4315508329723877, 0.5684491670276123, 4e-16),
        (0.0, 1.0, -10.0, 0.0, 1.0, 4e-16),
        (
            1.0,
            3e-310,
            1.0,
            0.36787944117144233,
            0.6321205588285577,
            4e-16,
        ),
        (
            0.0,
            4.7e-310,
            -2.99e-309,
            2.773194179411109e-252,
            1.0,
            8e-14,
        ),
        (0.3, 1.7, 100.9, 1.0, 1.995195079176978e-26, 6e-16),
        (-2.9, 0.07, 31.3, 1.0, 6.548239509229344e-213, 6e-16),
        (13.1, 0.3, 30.7, 1.0, 3.3219293749889463e-26, 6e-16),
        // An infinite scale: the remainder of the division is NaN.
        (
            -2.0,
            f64::INFINITY,
            1.0,
            0.36787944117144233,
            0.6321205588285577,
            4e-16,
        ),
    ] {
        let d = Gumbel::new(a, b).expect("valid parameters");
        let label = format!("Gumbel({a:?}, {b:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, x, cdf, sf, tolerance) in [
        (
            -BIG,
            BIG,
            BIG,
            0.9323323583816937,
            0.06766764161830635,
            4e-16,
        ),
        (
            -BIG,
            BIG,
            1.348269851146737e308,
            0.9589575006880506,
            0.0410424993119494,
            4e-16,
        ),
        (
            BIG,
            BIG,
            -BIG,
            0.06766764161830635,
            0.9323323583816937,
            4e-16,
        ),
        (0.7, 0.003, -1.3, 1.4767786401330708e-290, 1.0, 4e-16),
        (0.7, 0.003, 2.71, 1.0, 5.2682591383471455e-292, 4e-16),
        (0.7, 2.3, 0.9, 0.5416415239872568, 0.4583584760127432, 4e-16),
        // x - location overflows; and a scale whose remainders underflow.
        (
            1.3e308,
            9e306,
            -1.1e308,
            1.311546884834648e-12,
            0.9999999999986885,
            6e-16,
        ),
        (-1.7e308, 7e306, 9e307, 1.0, 3.698555202136651e-17, 6e-16),
        (0.0, 3e-312, -2e-310, 5.5719157892445315e-30, 1.0, 6e-16),
        (
            1e-310,
            7.3e-313,
            2.3e-310,
            1.0,
            2.284845236260005e-78,
            6e-16,
        ),
        (1e-309, 7e-312, 2e-311, 7.90210030122863e-62, 1.0, 6e-16),
    ] {
        let d = Laplace::new(a, b).expect("valid parameters");
        let label = format!("Laplace({a:?}, {b:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, x, cdf, sf, tolerance) in [
        (
            -BIG,
            BIG,
            BIG,
            0.8524163823495667,
            0.14758361765043326,
            4e-16,
        ),
        (
            0.0,
            1.0,
            -10000000000.0,
            3.1830988618379065e-11,
            0.999999999968169,
            4e-16,
        ),
        (
            0.0,
            1.0,
            10000000000.0,
            0.999999999968169,
            3.1830988618379065e-11,
            4e-16,
        ),
        (
            0.7,
            2.3,
            -1.7,
            0.24322847091593722,
            0.7567715290840628,
            4e-16,
        ),
        (
            0.7,
            2.3,
            0.9,
            0.5276096707117239,
            0.47239032928827607,
            4e-16,
        ),
        (0.0, 1e-10, -1e300, 3.183098861838e-311, 1.0, 4e-16),
        (
            BIG,
            BIG,
            -BIG,
            0.14758361765043326,
            0.8524163823495667,
            4e-16,
        ),
        (3.0, 1e-300, -100000.0, 3.183003371736755e-306, 1.0, 4e-16),
    ] {
        let d = Cauchy::new(a, b).expect("valid parameters");
        let label = format!("Cauchy({a:?}, {b:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, x, cdf, sf, tolerance) in [
        (
            -BIG,
            BIG,
            BIG,
            0.4795001221869535,
            0.5204998778130465,
            4e-16,
        ),
        (0.0, TINY, BIG, 1.0, 4.651557173616831e-230, 4e-16),
        (
            0.0,
            TINY,
            1.105653054146936e166,
            1.0,
            4.19403171776275e-159,
            4e-16,
        ),
        (0.0, 1.0, 0.00076, 4.1875840299704104e-288, 1.0, 3e-14),
        (0.3, 0.7, 0.3007, 1.795832784844348e-219, 1.0, 3e-14),
        (0.0, 1.0, 2.0, 0.4795001221869535, 0.5204998778130465, 4e-16),
        (0.3, 0.7, 1.1, 0.3495748061232982, 0.6504251938767017, 4e-16),
        (-1e308, 1e-10, 1e308, 1.0, 5.641895835477563e-160, 4e-16),
        // x - location overflows, and the quotient is above 1e10.
        (
            -1.5e308,
            1e290,
            1.5e308,
            0.9999999995393412,
            4.6065886596178063e-10,
            4e-16,
        ),
    ] {
        let d = Levy::new(a, b).expect("valid parameters");
        let label = format!("Levy({a:?}, {b:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, c, x, cdf, sf, tolerance) in [
        (0.0, 1.0, 0.0, 1e-17, 2e-17, 1.0, 4e-16),
        (
            0.0,
            1.0,
            1.0,
            0.9999999999999999,
            0.9999999999999998,
            2.220446049250313e-16,
            4e-16,
        ),
        (
            0.0,
            TINY,
            7.637340908749012e-152,
            2.778448436856347e-163,
            3.308722450212111e-24,
            1.0,
            4e-16,
        ),
        (
            0.0,
            1.0715086071862673e301,
            5.357543035931337e300,
            2.6787715179656683e300,
            0.125,
            0.875,
            4e-16,
        ),
        (
            0.0,
            9.332636185032189e-302,
            4.6663180925160944e-302,
            6.999477138774142e-302,
            0.875,
            0.125,
            4e-16,
        ),
        (-BIG, BIG, 0.0, 4.49423283715579e307, 0.875, 0.125, 4e-16),
        (-BIG, BIG, 0.0, -4.49423283715579e307, 0.125, 0.875, 4e-16),
        (-1.0, 3.0, 0.5, 0.7, 0.471, 0.529, 4e-16),
        (-1.0, 3.0, 0.5, 0.5, 0.375, 0.625, 4e-16),
    ] {
        let d = Triangular::new(a, b, c).expect("valid parameters");
        let label = format!("Triangular({a:?}, {b:?}, {c:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, b, x, cdf, sf, tolerance) in [
        (-1e308, 1e308, 0.0, 0.5, 0.5, 4e-16),
        (
            -1e308,
            1e308,
            9e307,
            0.9500000000000001,
            0.04999999999999998,
            4e-16,
        ),
        (-BIG, BIG, -6.741349255733685e307, 0.125, 0.875, 4e-16),
        (-1.0, 3.0, 0.5, 0.375, 0.625, 4e-16),
    ] {
        let d = Uniform::new(a, b).expect("valid parameters");
        let label = format!("Uniform({a:?}, {b:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
    for (a, x, cdf, sf, tolerance) in [
        (1, 1e-200, 7.978845608028653e-201, 1.0, 4e-16),
        (1, 1e-160, 7.978845608028654e-161, 1.0, 4e-16),
        (1, 1e-90, 7.978845608028654e-91, 1.0, 3e-15),
        (3, 2.0, 0.7385358700508894, 0.2614641299491106, 10e-16),
    ] {
        let d = Chi::new(a).expect("valid parameters");
        let label = format!("Chi({a:?}) at {x:e}");
        assert_close(&label, d.cdf(x), cdf, tolerance);
        assert_close(&label, d.sf(x), sf, tolerance);
    }
}

/// The quantiles of part 126 beyond the reference grid: the findings' own examples, parameters
/// that are no powers of two, and every branch. True values from the datasets' routes (mpmath
/// at 60 digits); each row ends with the relative error allowed, about twice the one found.
#[test]
fn continuous_quantiles_beyond_the_grid() {
    const BIG: f64 = 8.98846567431158e307; // 2^1023
    const TINY: f64 = 3.054936363499605e-151; // 2^-500
    const HUGE: f64 = 3.273390607896142e150; // 2^500
    for (a, b, p, quantile, tolerance) in [
        (3.5, TINY, 0.5, 2.7512099172225064e-151, 4e-16),
        (3.5, HUGE, 0.5, 2.9479451064801336e150, 4e-16),
        (3.5, HUGE, 0.0, 0.0, 4e-16),
        (2.1, HUGE, 1e-05, 1.3615904136475406e148, 4e-16),
        (100.0, 0.0009765625, 1e-50, 0.0003088161777508183, 4e-16),
        (0.02, 1e200, 1e-09, 1.000000025000025e-250, 8e-15),
        (0.004, 1e-200, 0.9, 3.580322723307114e-110, 10e-16),
        (1.7, 2.3, 1.0, f64::INFINITY, 4e-16),
    ] {
        let d = Weibull::new(a, b).expect("valid parameters");
        assert_close(
            &format!("Weibull({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, p, quantile, tolerance) in [
        (TINY, 0.03125, 0.9999999999, 3.054928274980468e169, 4e-16),
        (1e-10, 0.032, 0.9999999999, 3.1622694836784034e302, 4e-16),
        (1.0, 0.03, 0.7, 2.6871475212426013e17, 4e-16),
        (1.0, 0.003, 0.3, 4.3051338832829547e51, 4e-16),
        (1.0, 0.001, 1e-17, 1.00000000000001, 4e-16),
        (2.3, 1.7, 0.4, 3.1061834434394697, 4e-16),
        (2.3, 1.7, 0.0, 2.3, 4e-16),
        (2.3, 1.7, 1.0, f64::INFINITY, 4e-16),
    ] {
        let d = Pareto::new(a, b).expect("valid parameters");
        assert_close(
            &format!("Pareto({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, p, quantile, tolerance) in [
        (0.0, 1.0, 0.36787944117144233, 3.3784855259134224e-17, 4e-16),
        (0.0, 1.0, 0.36787944127144234, 2.7182823912192446e-10, 4e-16),
        (0.0, 10.0, 0.3679, 0.0005588469011184362, 4e-16),
        (0.0, 1.0, 0.28, -0.24134935598542942, 4e-16),
        (0.0, 1.0, 0.45, 0.22501067302940878, 4e-16),
        (0.0, 1.0, 1e-300, -6.537814919904156, 4e-16),
        (0.0, 1.0, 0.9999999999, 23.02585084715009, 4e-16),
        (-BIG, BIG, 0.9, 1.1238883801828629e308, 4e-16),
        (0.7, 2.3, 0.0, f64::NEG_INFINITY, 4e-16),
        (0.7, 2.3, 1.0, f64::INFINITY, 4e-16),
    ] {
        let d = Gumbel::new(a, b).expect("valid parameters");
        assert_close(
            &format!("Gumbel({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, p, quantile, tolerance) in [
        (-BIG, BIG, 0.95, 1.1708241396246928e308, 4e-16),
        (BIG, BIG, 0.05, -1.1708241396246936e308, 4e-16),
        (0.7, 2.3, 0.3, -0.4748989346617786, 4e-16),
        (0.7, 2.3, 0.0, f64::NEG_INFINITY, 4e-16),
        (0.7, 2.3, 1.0, f64::INFINITY, 4e-16),
    ] {
        let d = Laplace::new(a, b).expect("valid parameters");
        assert_close(
            &format!("Laplace({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, p, quantile, tolerance) in [
        (0.0, 1.0, 0.0, f64::NEG_INFINITY, 4e-16),
        (0.0, 1.0, 1.0, f64::INFINITY, 4e-16),
        (0.0, 1.0, 1e-20, -3.1830988618379067e19, 4e-16),
        (0.0, 1.0, 1e-10, -3183098861.837907, 4e-16),
        (0.0, 1.0, 0.9999999999, 3183098598.467148, 4e-16),
        (-BIG, BIG, 0.75, 0.0, 4e-16),
        (BIG, BIG, 0.25, 0.0, 4e-16),
        (-BIG, BIG, 0.875, 1.2711610061536464e308, 4e-16),
        (0.0, 1e-20, 5e-324, -6.442663821359281e302, 4e-16),
        (0.0, 1e-20, 1e-300, -3.1830988618379066e279, 4e-16),
        (0.7, 2.3, 0.2, -2.4656784170836987, 4e-16),
        (0.7, 2.3, 0.3, -0.9710478144123301, 4e-16),
        (0.7, 2.3, 0.45, 0.3357157872535666, 4e-16),
        (0.7, 2.3, 0.9, 7.778672135503084, 4e-16),
    ] {
        let d = Cauchy::new(a, b).expect("valid parameters");
        assert_close(
            &format!("Cauchy({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, p, quantile, tolerance) in [
        (-BIG, BIG, 0.5, 1.0769164661541097e308, 5e-16),
        (0.3, 0.7, 0.2, 0.7262121922644212, 4e-16),
        (0.3, 0.7, 0.0, 0.3, 4e-16),
        (0.3, 0.7, 1.0, f64::INFINITY, 4e-16),
        (0.0, 1e-10, 1e-300, 7.278695108077498e-14, 4e-16),
    ] {
        let d = Levy::new(a, b).expect("valid parameters");
        assert_close(
            &format!("Levy({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, c, p, quantile, tolerance) in [
        (0.0, 1.0, 0.0, 1e-20, 5e-21, 4e-16),
        (0.0, 1.0, 0.0, 1e-10, 5.000000000125e-11, 4e-16),
        (0.0, 1.0, 1.0, 0.9999999999, 0.99999999995, 4e-16),
        (
            0.0,
            1.0715086071862673e301,
            5.357543035931337e300,
            0.4,
            4.7919321682892267e300,
            4e-16,
        ),
        (
            0.0,
            9.332636185032189e-302,
            4.6663180925160944e-302,
            0.6,
            5.158954401230932e-302,
            4e-16,
        ),
        (
            0.0,
            TINY,
            7.637340908749012e-152,
            1e-300,
            1.5274681817498024e-301,
            4e-16,
        ),
        (-BIG, BIG, 0.0, 0.3, -2.026030101398426e307, 4e-16),
        (-BIG, BIG, 0.0, 0.9, 4.968701622074745e307, 4e-16),
        (-1.0, 3.0, 0.5, 0.0, -1.0, 4e-16),
        (-1.0, 3.0, 0.5, 0.2, 0.09544511501033226, 3e-15),
        (-1.0, 3.0, 0.5, 0.8, 1.585786437626905, 4e-16),
        (-1.0, 3.0, 0.5, 1.0, 3.0, 4e-16),
        (
            -1.0,
            0.0,
            -1.0,
            0.9999999999,
            -1.0000000413701846e-05,
            4e-16,
        ),
    ] {
        let d = Triangular::new(a, b, c).expect("valid parameters");
        assert_close(
            &format!("Triangular({a:?}, {b:?}, {c:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, p, quantile, tolerance) in [
        (-1.0, 9.0, 0.1, 5.551115123125783e-17, 4e-16),
        (
            -10000000000.0,
            1.0,
            0.999999999999999,
            0.9999900079927774,
            4e-16,
        ),
        (-1e308, 1e308, 0.5, 0.0, 4e-16),
        (-1e308, 1e308, 0.9, 8.000000000000001e307, 4e-16),
        (-BIG, BIG, 0.3, -3.595386269724632e307, 4e-16),
        (0.1, 0.7, 0.3, 0.27999999999999997, 4e-16),
        // The sum cancels: the rounding error of the width counts.
        (-0.3, 0.1, 0.75, 6.938893903907228e-18, 4e-16),
        (-0.1, 0.9, 0.1, 2.7755575615628915e-18, 4e-16),
    ] {
        let d = Uniform::new(a, b).expect("valid parameters");
        assert_close(
            &format!("Uniform({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, b, p, quantile, tolerance) in [
        (150.0, 1.0, 0.5, 0.006681508583437417, 4e-16),
        (150.0, 1.0, 1e-100, 0.0017296089000173908, 4e-16),
        (0.1, 1.0, 0.999999999999999, 1.6598386301668927e150, 5e-14),
        (0.5, 1.0, 0.999999999999999, 1.2752773318461996e30, 3e-15),
        (1.0, 1.0, 5e-324, 0.001343291471963653, 4e-16),
        (10000.0, 1.0, 0.5000000001, 0.0001000033334249437, 4e-16),
        (2.0, 3.0, 5e-324, 0.003994339265666591, 4e-16),
        (300.0, 2.0, 5e-324, 0.001309285745214975, 4e-16),
        (1000000.0, 1.0, 5e-324, 9.62499216260779e-07, 4e-16),
        (
            0.05,
            1e-20,
            0.9999999999999999,
            2.1136750842274126e299,
            4e-16,
        ),
        (0.001, 1.0, 0.4, 1.2562445061426903e222, 4e-14),
        (0.0005, 1e-100, 0.35, 2.6533206649428633e274, 4e-16),
    ] {
        let d = InverseGamma::new(a, b).expect("valid parameters");
        assert_close(
            &format!("InverseGamma({a:?}, {b:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
    for (a, p, quantile, tolerance) in [
        (1, 1e-300, 1.2533141373155002e-300, 4e-16),
        (1, 5e-324, 5e-324, 4e-16),
        (1, 1e-120, 1.2533141373155002e-120, 4e-16),
        (2, 5e-324, 3.1434555694052576e-162, 4e-16),
        (10, 5e-324, 1.0661334955280734e-32, 2e-15),
        (300, 5e-324, 0.8897194915468506, 4e-16),
        (3, 0.5, 1.5381722544550522, 4e-16),
        (3, 0.999999999999999, 8.540734082684544, 4e-16),
    ] {
        let d = Chi::new(a).expect("valid parameters");
        assert_close(
            &format!("Chi({a:?}) at {p:e}"),
            d.inverse_cdf(p),
            quantile,
            tolerance,
        );
    }
}

/// What part 126 leaves as it was: the constructors' errors, the ends of the support, and
/// answers for ordinary numbers, equal to statrs's own to within a few ulps.
#[test]
fn continuous_distributions_agree_with_statrs() {
    use statrs::distribution as up;
    use statrs::statistics::{Max as _, Min as _};

    /// Compares one distribution with statrs's own of the same parameters. Levy's cdf and sf
    /// have the errors of statrs's `erfc`, 1e-10 (finding 004).
    macro_rules! agree {
        ($name:ident, ($($arg:expr),*), $xs:expr) => {
            match ($name::new($($arg),*), up::$name::new($($arg),*)) {
                (Err(fix), Err(up)) => assert_eq!(fix, up),
                (Ok(fix), Ok(up)) => {
                    let label = format!("{up:?}");
                    let tolerance = if label.starts_with("Levy") { 2e-10 } else { 2e-14 };
                    assert_eq!((fix.min(), fix.max()), (up.min(), up.max()), "{label}");
                    // The same private fields, also those that only statrs's densities use.
                    assert_eq!(format!("{fix:?}"), format!("{up:?}"));
                    for x in $xs {
                        let at = format!("{label} at {x}");
                        assert_close(&at, fix.cdf(x), ContinuousCDF::cdf(&up, x), tolerance);
                        assert_close(&at, fix.sf(x), ContinuousCDF::sf(&up, x), tolerance);
                    }
                    for p in [0.01, 0.1, 0.24, 0.26, 0.4, 0.6, 0.74, 0.76, 0.9] {
                        let at = format!("{label}, quantile at {p}");
                        assert_close(&at, fix.inverse_cdf(p), up.inverse_cdf(p), 1e-13);
                    }
                    for p in [-0.1, 1.1, f64::NAN] {
                        assert!(fix.try_inverse_cdf(p).is_err(), "{label} at {p}");
                    }
                }
                (fix, up) => panic!("{fix:?}, not {up:?}"),
            }
        };
    }
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    let line = [-inf, -40.0, -3.0, -0.4, 0.5, 0.7, 2.0, 3.1, 9.0, 40.0, inf];
    for rate in [0.4, 1.0, 3.0, 0.0, -1.0, nan] {
        agree!(Exp, (rate), line);
    }
    for (a, b) in [
        (0.7, 2.3),
        (3.0, 0.8),
        (0.0, 1.0),
        (-1.0, 1.0),
        (nan, 1.0),
        (1.0, 0.0),
        (1.0, -1.0),
        (1.0, nan),
        (inf, 1.0),
    ] {
        if a.is_infinite() {
            agree!(Levy, (a, b), line);
        } else {
            agree!(Weibull, (a, b), line);
            agree!(Pareto, (a, b), line);
            agree!(InverseGamma, (a, b), line);
            agree!(Gumbel, (a, b), [-3.0, -0.4, 0.5, 0.7, 2.0, 3.1, 9.0, inf]);
            agree!(Laplace, (a, b), line);
            agree!(Cauchy, (a, b), line);
        }
        agree!(Levy, (a, b), line);
        agree!(Levy, (b, a), line);
    }
    for (a, b) in [
        (-1.0, 3.0),
        (0.5, 3.0),
        (2.0, 2.0),
        (3.0, 1.0),
        (nan, 1.0),
        (0.0, nan),
        (-inf, 0.0),
        (0.0, inf),
    ] {
        agree!(Uniform, (a, b), line);
        for c in [0.5, 3.0, -1.0, -2.0, 4.0, nan, inf] {
            agree!(Triangular, (a, b, c), line);
        }
    }
    for k in [0, 1, 2, 7] {
        agree!(Chi, (k), line);
    }
    for v in [-inf, -3.0, 0.0, 1e-300, 2.0, inf] {
        let d = dirac(v);
        assert_eq!((d.min(), d.max()), (v, v));
        for p in [0.0, 1e-300, 0.5, 0.9, 1.0] {
            assert_eq!(d.inverse_cdf(p).to_bits(), v.to_bits(), "Dirac({v}) at {p}");
        }
    }
    let d = dirac(2.0);
    for (x, cdf) in [(-inf, 0.0), (1.0, 0.0), (2.0, 1.0), (3.0, 1.0)] {
        assert_eq!((d.cdf(x), d.sf(x)), (cdf, 1.0 - cdf), "Dirac(2) at {x}");
    }
    assert_eq!(Dirac::new(nan).err(), up::Dirac::new(nan).err());
}

/// A user's distribution with one jump, whose cdf is NaN far out, as a formula such as
/// x / (1 + x) can be. It has no sf of its own, and counts the calls of its cdf.
struct Jump {
    at: f64,
    support: (f64, f64),
    calls: std::cell::Cell<u32>,
}

impl statrs::statistics::Min<f64> for Jump {
    fn min(&self) -> f64 {
        self.support.0
    }
}

impl statrs::statistics::Max<f64> for Jump {
    fn max(&self) -> f64 {
        self.support.1
    }
}

impl FixedCDF<f64, f64> for Jump {
    fn cdf(&self, x: f64) -> f64 {
        self.calls.set(self.calls.get() + 1);
        if x.abs() > 1e305 {
            f64::NAN
        } else if x < self.at {
            0.25
        } else {
            0.875
        }
    }
}

/// The default quantile finds the smallest x with cdf(x) >= p to the last bit, by the cdf or by the
/// trait's default sf, in few calls, and does not ask for the cdf where it need not.
#[test]
fn default_quantile_finds_a_jump_exactly() {
    let inf = f64::INFINITY;
    let mut state = 126_u64;
    for i in 0..400 {
        // 0.5 to 1 times a power of ten from 1e-300 to 1e300 (Knuth's generator, TAOCP 3.3.4).
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let mantissa =
            0.5 + f64::from(u32::try_from(state >> 32).expect("32 bits")) / 2f64.powi(33);
        let size = mantissa * 10f64.powi(i * 3 / 2 - 300);
        let doublings = size.log2().max(0.0);
        for (at, support, limit) in [
            (size, (-inf, inf), doublings + 66.0),
            (size, (0.0, inf), doublings + 66.0),
            (size, (size / 8.0, size * 3.0), 56.0),
            (size, (size / 1e9, (size * 1e9).min(1e304)), 60.0),
            (-size, (-inf, inf), doublings + 66.0),
            (-size, (-inf, 0.0), doublings + 66.0),
        ] {
            for p in [0.5, 0.75] {
                let calls = std::cell::Cell::new(0);
                let d = Jump { at, support, calls };
                let got = d.inverse_cdf(p);
                assert_eq!(
                    got.to_bits(),
                    at.to_bits(),
                    "{got:e}, not {at:e}, {support:?}"
                );
                let calls = f64::from(d.calls.get());
                assert!(calls <= limit, "{at:e}, {support:?}: {calls} calls");
            }
        }
    }
}

/// The quantiles that part 126 changes panic for a `p` outside [0, 1], as statrs's do, but at
/// 0 and 1 they do not; a Gumbel quantile is infinite outside, as before.
#[test]
fn continuous_quantiles_refuse_what_is_no_probability() {
    use std::panic::{AssertUnwindSafe, catch_unwind};
    let user = User(integrands::UserDistribution::new(0.0, 1.0));
    for p in [-0.1, 1.5, f64::NAN] {
        let quantiles: [&dyn Fn() -> f64; 10] = [
            &|| Weibull::new(1.0, 1.0).unwrap().inverse_cdf(p),
            &|| Pareto::new(1.0, 1.0).unwrap().inverse_cdf(p),
            &|| Laplace::new(1.0, 1.0).unwrap().inverse_cdf(p),
            &|| Cauchy::new(1.0, 1.0).unwrap().inverse_cdf(p),
            &|| Levy::new(1.0, 1.0).unwrap().inverse_cdf(p),
            &|| Triangular::new(0.0, 1.0, 0.5).unwrap().inverse_cdf(p),
            &|| Uniform::new(0.0, 1.0).unwrap().inverse_cdf(p),
            &|| inverse_gamma(1.0).inverse_cdf(p),
            &|| chi(2.0).inverse_cdf(p),
            &|| user.inverse_cdf(p),
        ];
        for (i, quantile) in quantiles.iter().enumerate() {
            let got = catch_unwind(AssertUnwindSafe(quantile));
            assert!(got.is_err(), "quantile {i} at {p}: {got:?}");
        }
    }
    let gumbel = Gumbel::new(1.0, 1.0).unwrap();
    assert_eq!(
        gumbel.inverse_cdf(-0.1).to_bits(),
        f64::NEG_INFINITY.to_bits()
    );
    assert_eq!(gumbel.inverse_cdf(1.5).to_bits(), f64::INFINITY.to_bits());
}

/// The multivariate normal density (patch 0004) beyond the reference grid, `pdf` beside
/// `ln_pdf`, and Student's t with infinite degrees of freedom, which is the same. True values from the route
/// of `multivariate_normal_logpdf` (exact determinant and quadratic form, mpmath at 60 digits).
#[test]
fn multivariate_normal_beyond_the_grid() {
    let dog = Watchdog::start("multivariate_normal_beyond_the_grid");
    let check = |x: Vec<f64>, mean: Vec<f64>, cov: Vec<f64>, ln_pdf: f64, pdf: f64| {
        let label = format!("{} variables, variance {:e}", x.len(), cov[0]);
        let x = DVector::from_vec(x);
        let normal = MultivariateNormal::new(mean.clone(), cov.clone()).expect("valid parameters");
        let t = MultivariateStudent::new(mean, cov, f64::INFINITY).expect("valid parameters");
        let results = dog.time(|| {
            [
                (normal.ln_pdf(&x), normal.pdf(&x)),
                (t.ln_pdf(&x), t.pdf(&x)),
            ]
        });
        for (l, p) in results {
            assert_close(&label, l, ln_pdf, 8e-16);
            // The exponent's rounding error, up to 709 units in the last place.
            assert_close(&label, p, pdf, 4e-16 * ln_pdf.abs().max(4.0));
        }
    };
    let independent = |d: usize, variance: f64, x: f64, ln_pdf: f64, pdf: f64| {
        let cov = DMatrix::from_diagonal_element(d, d, variance);
        check(
            vec![x; d],
            vec![0.0; d],
            cov.as_slice().to_vec(),
            ln_pdf,
            pdf,
        );
    };
    independent(
        1,
        8.0,
        1.0,
        -2.021_159_304_044_590_8,
        0.132_501_766_172_014_28,
    );
    independent(
        100,
        1e-4,
        0.0,
        368.623_165_278_341_84,
        1.233_123_522_100_336_4e160,
    );
    independent(
        150,
        100.0,
        0.0,
        -483.228_543_929_807_8,
        1.369_335_518_166_150_6e-210,
    );
    independent(
        10,
        1e-40,
        1e-20,
        446.327_633_266_762_4,
        6.880_630_697_635_051e193,
    );
    independent(
        2,
        1e200,
        0.0,
        -462.354_895_665_218_5,
        1.591_549_430_918_953_3e-201,
    );
    // The normalization alone overflows; then the density too, and only the logarithm is left.
    independent(
        200,
        1e-4,
        0.01,
        637.246_330_556_683_7,
        5.656_723_797_869_174e276,
    );
    independent(200, 1e-4, 0.0, 737.246_330_556_683_7, f64::INFINITY);
    let cov = vec![4.0, 2.0, -1.0, 2.0, 5.0, 0.5, -1.0, 0.5, 3.0];
    check(
        vec![0.5, -1.0, 2.0],
        vec![0.25, 0.5, -0.75],
        cov,
        -7.011_216_264_170_986_5,
        9.017_112_021_478_563e-4,
    );
    check(
        vec![1e-150, -2e-150],
        vec![0.0; 2],
        vec![1e-300, 5e-301, 5e-301, 2e-300],
        686.372_128_652_122_3,
        1.223_567_705_464_558_5e298,
    );
    check(
        vec![1e150, -2e150],
        vec![0.0; 2],
        vec![1e300, 5e299, 5e299, 2e300],
        -695.178_927_144_305,
        1.223_567_705_464_558_7e-302,
    );
    // Infinite variances: the density is 0.
    check(
        vec![10.0; 2],
        vec![0.0; 2],
        vec![f64::INFINITY, 0.0, 0.0, f64::INFINITY],
        f64::NEG_INFINITY,
        0.0,
    );
}

/// The constructors of the multivariate normal distribution: statrs's code, so its errors, and
/// the same distribution from a covariance and from its Cholesky factor.
#[test]
fn multivariate_constructors_agree_with_statrs() {
    use statrs::distribution::{MultivariateNormal as UpNormal, MultivariateStudent as UpStudent};
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    let unit = [1.0, 0.0, 0.0, 1.0];
    for (mean, cov) in [
        (vec![0.0; 2], vec![1.0, 0.5, 0.25, 1.0]),
        (vec![0.0; 2], vec![1.0, 2.0, 2.0, 1.0]),
        (vec![0.0, nan], unit.to_vec()),
        (vec![0.0; 2], vec![1.0, 0.0, 0.0, nan]),
    ] {
        let (new, old) = (
            MultivariateNormal::new(mean.clone(), cov.clone()),
            UpNormal::new(mean.clone(), cov.clone()),
        );
        assert_eq!(new.expect_err("invalid"), old.expect_err("invalid"));
        let (new, old) = (
            MultivariateStudent::new(mean.clone(), cov.clone(), 3.0),
            UpStudent::new(mean, cov, 3.0),
        );
        assert_eq!(new.expect_err("invalid"), old.expect_err("invalid"));
    }
    for freedom in [nan, 0.0, -1.0] {
        let (new, old) = (
            MultivariateStudent::new(vec![0.0; 2], unit.to_vec(), freedom),
            UpStudent::new(vec![0.0; 2], unit.to_vec(), freedom),
        );
        assert_eq!(new.expect_err("invalid"), old.expect_err("invalid"));
    }
    // Different dimensions, and a matrix that is not square.
    let (mean, eye) = (DVector::zeros(3), DMatrix::identity(2, 2));
    let wide = DMatrix::identity(2, 3);
    let chol = Cholesky::new(eye.clone()).expect("positive definite");
    for (new, old) in [
        (
            MultivariateNormal::new_from_nalgebra(mean.clone(), eye.clone()),
            UpNormal::new_from_nalgebra(mean.clone(), eye.clone()),
        ),
        (
            MultivariateNormal::new_from_nalgebra(DVector::zeros(2), wide.clone()),
            UpNormal::new_from_nalgebra(DVector::zeros(2), wide.clone()),
        ),
        (
            MultivariateNormal::new_from_cholesky(mean.clone(), chol.clone()),
            UpNormal::new_from_cholesky(mean.clone(), chol),
        ),
    ] {
        assert_eq!(new.expect_err("invalid"), old.expect_err("invalid"));
    }
    for (location, scale) in [(mean, eye), (DVector::zeros(2), wide)] {
        let (new, old) = (
            MultivariateStudent::new_from_nalgebra(location.clone(), scale.clone(), 3.0),
            UpStudent::new_from_nalgebra(location, scale, 3.0),
        );
        assert_eq!(new.expect_err("invalid"), old.expect_err("invalid"));
    }
    // An exact factor: L = (2, 0; 1, 2).
    let mean = DVector::from_vec(vec![1.0, -2.0]);
    let cov = DMatrix::from_vec(2, 2, vec![4.0, 2.0, 2.0, 5.0]);
    let chol = Cholesky::new(cov.clone()).expect("positive definite");
    assert_eq!(
        MultivariateNormal::new_from_cholesky(mean.clone(), chol).expect("valid"),
        MultivariateNormal::new_from_nalgebra(mean, cov).expect("valid")
    );
    // Finite degrees of freedom: statrs's density, to a few ulps.
    for freedom in [0.5, 1.0, 3.0, 40.0] {
        for x in [[0.0, 0.0], [1.0, -2.0], [30.0, 0.5]] {
            let parameters = || (vec![0.5, -1.0], vec![2.0, 0.5, 0.5, 1.0], freedom);
            let (location, scale, freedom) = parameters();
            let new = MultivariateStudent::new(location, scale, freedom).expect("valid");
            let (location, scale, freedom) = parameters();
            let old = UpStudent::new(location, scale, freedom).expect("valid");
            let x = DVector::from_vec(x.to_vec());
            assert_close("pdf", new.pdf(&x), old.pdf(&x), 2e-14);
            assert_close("ln_pdf", new.ln_pdf(&x), old.ln_pdf(&x), 2e-14);
        }
    }
    let infinite = MultivariateNormal::new(vec![0.0; 2], vec![inf, 0.0, 0.0, inf]);
    assert!(infinite.is_ok(), "infinite variances are allowed");
}

/// A density and its logarithm within `tolerances`: the density relative to the smallest normal
/// double below it (conventions.md), the logarithm absolute below 1.
fn assert_density(label: &str, got: (f64, f64), want: (f64, f64), tolerances: (f64, f64)) {
    let near = |got: f64, want: f64, error: f64| {
        got.to_bits() == want.to_bits() || (got - want).abs() <= error
    };
    let ((pdf, ln_pdf), (want_pdf, want_ln)) = (got, want);
    assert!(
        near(
            pdf,
            want_pdf,
            tolerances.0 * want_pdf.max(f64::MIN_POSITIVE)
        ),
        "{label}: pdf {pdf:e}, not {want_pdf:e}"
    );
    assert!(
        near(ln_pdf, want_ln, tolerances.1 * want_ln.abs().max(1.0)),
        "{label}: ln_pdf {ln_pdf:e}, not {want_ln:e}"
    );
}

/// The densities of `Exp`, `InverseGamma`, `Chi` and `FisherSnedecor` (part 126) beyond the
/// reference grid: other scales, parameters that are no round numbers and every branch. True
/// values from the datasets' formulas (mpmath at 400 digits); each row ends with the errors
/// allowed, about twice the ones found.
#[test]
fn more_densities_beyond_the_grid() {
    let dog = Watchdog::start("more_densities_beyond_the_grid");
    let check = |label: String, density: &dyn Fn() -> (f64, f64), want, tolerances| {
        assert_density(&label, dog.time(density), want, tolerances);
    };
    for (rate, x, pdf, ln_pdf, error, ln_error) in [
        (
            100000.0,
            0.0072,
            2.032230802424333e-308,
            -708.4870745350297,
            4.6e-16,
            3.0e-16,
        ),
        (
            1e16,
            7.45e-14,
            2.8223507304719906e-308,
            -708.1586385120952,
            4.0e-16,
            3.0e-16,
        ),
        (
            1e100,
            7.6e-98,
            8.63363637721323e-231,
            -529.7414907005955,
            4.0e-16,
            3.0e-16,
        ),
        (
            1e300,
            1.3e-297,
            2.613205272531567e-265,
            -609.2244721017864,
            7.6e-16,
            3.0e-16,
        ),
        (
            0.3,
            7.0,
            0.036736928475894576,
            -3.303972804325936,
            4.0e-16,
            3.2e-16,
        ),
        (3.0, 0.0, 3.0, 1.0986122886681098, 4.0e-16, 3.0e-16),
        (
            7.0,
            99.0,
            7.568713760486386e-301,
            -691.0540898509447,
            4.0e-16,
            3.0e-16,
        ),
        (
            1e300,
            7.61e-298,
            3.1761373257266345e-31,
            -70.22447210178638,
            9.2e-16,
            1.9e-15,
        ),
        (
            1.7e308,
            1e-310,
            1.6713442638793464e308,
            709.7098368932283,
            4.0e-16,
            3.0e-16,
        ),
    ] {
        let d = Exp::new(rate).expect("valid parameters");
        let density = || (d.pdf(x), d.ln_pdf(x));
        let label = format!("Exp({rate}) at {x}");
        check(label, &density, (pdf, ln_pdf), (error, ln_error));
    }
    for (shape, rate, x, pdf, ln_pdf, error, ln_error) in [
        (
            150.0,
            1.0,
            0.006666666666666667,
            732.4967127788224,
            6.59645885320719,
            4.0e-16,
            3.0e-16,
        ),
        (
            180.0,
            180.0,
            1.0,
            5.349894974356185,
            1.6770769297537647,
            4.0e-16,
            3.0e-16,
        ),
        (
            180.0,
            180.0,
            1.13,
            1.3016725421572888,
            0.26365000843457287,
            4.0e-16,
            3.0e-16,
        ),
        (
            10000.0,
            3.0,
            0.000297,
            80923.47738864983,
            11.301259263525067,
            4.0e-16,
            3.0e-16,
        ),
        (
            10000000000.0,
            0.7,
            7.0001e-11,
            205426576240007.03,
            32.956109792784424,
            4.0e-16,
            3.0e-16,
        ),
        (
            1000000000000000.0,
            1.3,
            1.3000000401e-15,
            6.030513886874843e21,
            50.151119181686845,
            4.0e-16,
            3.0e-16,
        ),
        (
            0.3,
            1e-200,
            1e-203,
            1.347780207382183e-231,
            -531.5986975333321,
            4.0e-16,
            3.0e-16,
        ),
        (
            1.0,
            1e-200,
            1e-160,
            1e120,
            276.3102111592855,
            4.0e-16,
            3.0e-16,
        ),
        (0.01, 1.0, 0.001, 0.0, -997.62264704627, 4.0e-16, 3.0e-16),
        (0.75, 1.0, 1e200, 0.0, -806.1080634993473, 4.0e-16, 3.0e-16),
        (
            1e-300,
            2.0,
            5.0,
            1.3406400920712786e-301,
            -692.7849658106478,
            4.0e-16,
            3.0e-16,
        ),
        (
            3.0,
            5e-324,
            1e-100,
            0.0,
            -1312.9793257470856,
            4.0e-16,
            5.7e-16,
        ),
        (
            37.3,
            2.9,
            0.0613,
            12.653361525788306,
            2.537922913136597,
            4.3e-16,
            3.0e-16,
        ),
        (
            2.7,
            3.1,
            0.9,
            0.6474942348597293,
            -0.4346453891396201,
            6.1e-16,
            6.0e-16,
        ),
        (
            6.2,
            0.3,
            0.004,
            1.668417190421913e-21,
            -47.84241156604992,
            9.1e-16,
            3.0e-16,
        ),
        (
            523.7,
            11.3,
            0.0231,
            120.15704750980711,
            4.788799616390768,
            4.0e-16,
            3.0e-16,
        ),
        (
            1.0,
            3.0,
            0.7,
            0.08426808203908408,
            -2.4737521091687116,
            4.0e-16,
            3.0e-16,
        ),
        (2.0, 1e200, 3e197, 0.0, -776.4229229612004, 4.0e-16, 3.0e-16),
        (
            88.8,
            1e-140,
            1.3e-142,
            1.2067206587321784e142,
            327.1549896861287,
            4.4e-16,
            3.0e-16,
        ),
        (
            1000000.0,
            3e-295,
            2.9991e-301,
            1.2716512168392261e303,
            697.9235994039158,
            4.0e-16,
            3.0e-16,
        ),
        (
            1000000.0,
            3e200,
            3.0021e194,
            1.0403559553978062e-192,
            -442.05677493545716,
            4.0e-16,
            3.0e-16,
        ),
        (
            100000000.0,
            3e-310,
            3.0002e-318,
            f64::INFINITY,
            739.1952113044418,
            4.0e-16,
            3.0e-16,
        ),
        (
            0.3,
            2.0,
            3.0,
            0.05065504325387696,
            -2.9827164825853014,
            4.0e-16,
            3.0e-16,
        ),
        (
            0.7,
            1.0,
            0.02,
            1.1487663524523527e-19,
            -43.61042813730382,
            4.4e-16,
            3.0e-16,
        ),
        (
            1.0,
            1e-310,
            0.7,
            2.0408163265306e-310,
            -713.0880289402767,
            4.0e-16,
            3.0e-16,
        ),
        (
            1000000000000.0,
            3e-300,
            2.99994e-312,
            1.8305796912450755e230,
            530.1992040764947,
            9.7e-14,
            3.0e-16,
        ),
        (
            1000000000000.0,
            3e-300,
            3.00007e-312,
            7.995435066951318e198,
            457.9907191750062,
            3.8e-14,
            3.0e-16,
        ),
        (
            1000000.0,
            3e-310,
            2.9557e-316,
            6.797124435425436e269,
            621.3118896609993,
            1.4e-13,
            3.0e-16,
        ),
        (
            1000000.0,
            3e-310,
            3.0451e-316,
            1.0212318422865585e270,
            621.7189846955356,
            1.7e-14,
            3.0e-16,
        ),
    ] {
        let d = InverseGamma::new(shape, rate).expect("valid parameters");
        let density = || (d.pdf(x), d.ln_pdf(x));
        let label = format!("InverseGamma({shape}, {rate}) at {x}");
        check(label, &density, (pdf, ln_pdf), (error, ln_error));
    }
    for (freedom, x, pdf, ln_pdf, error, ln_error) in [
        (
            1,
            5e-324,
            0.7978845608028654,
            -0.22579135264472744,
            4.0e-16,
            3.0e-16,
        ),
        (
            1,
            37.0,
            4.240013103049211e-298,
            -684.7257913526447,
            4.0e-16,
            3.0e-16,
        ),
        (
            1,
            0.3,
            0.7627756309210482,
            -0.2707913526447274,
            4.0e-16,
            3.0e-16,
        ),
        (2, 1e-160, 1e-160, -368.4136148790473, 9.4e-14, 3.1e-16),
        (
            2,
            1.7,
            0.40076833014496804,
            -0.9143717489378296,
            4.0e-16,
            3.0e-16,
        ),
        (
            3,
            1e-120,
            7.978845608028653e-241,
            -552.8462136712157,
            1.2e-13,
            3.0e-16,
        ),
        (
            3,
            2.3,
            0.29970005930614046,
            -1.204973106774519,
            4.0e-16,
            3.0e-16,
        ),
        (
            4,
            0.9,
            0.24311304755791394,
            -1.4142287275334242,
            4.7e-16,
            4.3e-16,
        ),
        (
            160,
            38.6,
            9.855324340545186e-213,
            -488.1626129564007,
            2.1e-14,
            3.0e-16,
        ),
        (
            160,
            39.0,
            9.232336746005227e-219,
            -502.0434231806417,
            2.0e-14,
            3.0e-16,
        ),
        (
            160,
            12.6,
            0.5644341827808457,
            -0.5719314960237641,
            4.0e-16,
            3.0e-16,
        ),
        (
            161,
            12.7,
            0.5630254887834919,
            -0.5744303787171704,
            4.0e-16,
            3.0e-16,
        ),
        (
            10000,
            103.3,
            1.1445116508928911e-05,
            -11.377947424713883,
            5.7e-16,
            3.0e-16,
        ),
        (
            1000000,
            1001.7,
            0.03135354046616485,
            -3.4624280847497393,
            4.0e-16,
            3.0e-16,
        ),
        (
            1000000,
            993.1,
            1.0711929502212176e-21,
            -48.28551401869931,
            4.0e-16,
            3.0e-16,
        ),
        (
            10000000000,
            100001.7,
            0.03135550070127081,
            -3.462365566329106,
            4.0e-16,
            3.0e-16,
        ),
        (
            1000000000000000,
            31622777.9,
            0.1045604475276869,
            -2.257989929571209,
            4.0e-16,
            3.0e-16,
        ),
        (
            1000000000000000,
            31622775.1,
            0.0591653541845358,
            -2.8274191417773964,
            4.0e-16,
            3.0e-16,
        ),
        (
            7,
            30.1,
            7.238957075316178e-190,
            -435.511690523218,
            3.5e-15,
            3.0e-16,
        ),
        (
            57,
            4.3,
            2.6438271097343115e-06,
            -12.84328302777459,
            7.4e-15,
            6.5e-16,
        ),
        (1, 1e200, 0.0, f64::NEG_INFINITY, 4.0e-16, 3.0e-16),
        (
            1000000000000000000,
            1000000000.7,
            0.34563740692905315,
            -1.0623650102675712,
            4.1e-16,
            3.0e-16,
        ),
    ] {
        let d = Chi::new(freedom).expect("valid parameters");
        let density = || (d.pdf(x), d.ln_pdf(x));
        let label = format!("Chi({freedom}) at {x}");
        check(label, &density, (pdf, ln_pdf), (error, ln_error));
    }
    for (d1, d2, x, pdf, ln_pdf, error, ln_error) in [
        (
            150.0,
            150.0,
            1.0,
            2.43894429321297,
            0.8915652789618638,
            4.6e-16,
            3.8e-16,
        ),
        (
            1000.0,
            1000.0,
            1.1,
            1.8425628922550632,
            0.6111574786942172,
            7.0e-16,
            6.7e-16,
        ),
        (
            100000.0,
            10.0,
            0.3,
            0.010333302539781116,
            -4.572383343190723,
            4.0e-16,
            3.0e-16,
        ),
        (
            100000.0,
            100000.0,
            1.01,
            18.116366248898405,
            2.896815742364107,
            4.0e-16,
            3.0e-16,
        ),
        (
            10000000000.0,
            10000000000.0,
            1.00002,
            12098.415241254896,
            9.400829751210162,
            5.2e-16,
            3.0e-16,
        ),
        (
            1000000000000000.0,
            1000000000000000.0,
            1.00000003,
            5636661.168445797,
            15.54480245676782,
            4.0e-16,
            3.0e-16,
        ),
        (
            1000000000000000.0,
            30.0,
            2.0,
            0.04239083672127946,
            -3.1608230551646144,
            4.0e-16,
            3.0e-16,
        ),
        (
            30.0,
            1000000000000000.0,
            0.5,
            0.16956334688511784,
            -1.7745286940447236,
            4.0e-16,
            3.0e-16,
        ),
        (
            30.0,
            100.0,
            1e-20,
            3.4333849406447705e-273,
            -627.3721837496641,
            3.8e-14,
            3.0e-16,
        ),
        (5.0, 10.0, 1e100, 0.0, -1374.0136923576897, 4.0e-16, 3.0e-16),
        (
            0.5,
            0.5,
            1e-300,
            1.3483815029709485e224,
            516.0779658171888,
            1.8e-14,
            3.0e-16,
        ),
        (1.0, 2.0, 1e300, 0.0, -1381.5510557964274, 4.0e-16, 3.0e-16),
        (
            1e-200,
            3.0,
            2.0,
            2.5e-201,
            -461.90331295992905,
            4.0e-16,
            3.0e-16,
        ),
        (
            3.0,
            1e-200,
            0.5,
            1e-200,
            -460.51701859880916,
            4.0e-16,
            3.0e-16,
        ),
        (
            1e200,
            1e200,
            1.0,
            1.9947114020071634e99,
            228.64642358563995,
            4.0e-16,
            3.0e-16,
        ),
        (
            2.0,
            1e-300,
            10000000000.0,
            5e-311,
            -714.4945260087142,
            4.0e-16,
            3.0e-16,
        ),
        (
            1e-300,
            2.0,
            1e-10,
            4.9999999999999996e-291,
            -668.4428241488332,
            4.0e-16,
            3.0e-16,
        ),
        (
            2.7,
            3.9,
            0.77,
            0.4167555210627721,
            -0.8752555095379135,
            4.0e-16,
            3.0e-16,
        ),
        (
            12.3,
            47.1,
            1.9,
            0.14793763608531063,
            -1.9109644718245509,
            3.3e-15,
            1.8e-15,
        ),
        (
            47.1,
            12.3,
            0.31,
            0.048563332629048446,
            -3.024886505486742,
            2.8e-15,
            7.6e-16,
        ),
        (
            733.1,
            9131.7,
            0.913,
            2.045281023805049,
            0.7155352000070774,
            4.0e-16,
            3.0e-16,
        ),
        (
            9131.7,
            733.1,
            1.17,
            0.11493303470007744,
            -2.163405627181276,
            4.0e-16,
            3.0e-16,
        ),
        (
            1300000.0,
            21000.0,
            1.021,
            4.328485781959904,
            1.465217776918361,
            4.0e-16,
            3.0e-16,
        ),
        (
            21000.0,
            1300000.0,
            0.979,
            4.106048552477199,
            1.412461143289908,
            4.1e-16,
            3.0e-16,
        ),
        (
            3300000000000.0,
            770000000000.0,
            1.0000021,
            111986.97673894053,
            11.626137864399688,
            5.7e-16,
            3.0e-16,
        ),
        (
            0.7,
            0.3,
            4.1,
            0.018509530112523122,
            -3.9894695383200784,
            6.1e-16,
            3.0e-16,
        ),
        (
            1.0,
            1.0,
            1.0,
            0.15915494309189535,
            -1.8378770664093456,
            4.0e-16,
            3.0e-16,
        ),
        (2.0, 2.0, 3.0, 0.0625, -2.772588722239781, 4.9e-16, 3.0e-16),
        (2.0, 3.0, 5e-324, 1.0, -1e-323, 9.6e-14, 9.6e-14),
        (2.0, 0.4, 1e-310, 1.0, -6e-310, 1.1e-13, 1.1e-13),
        (
            3.0,
            2.0,
            1e-309,
            8.714212528966695e-155,
            -354.73573409730966,
            6.1e-16,
            3.0e-16,
        ),
        (
            0.02,
            3.0,
            1e-320,
            f64::INFINITY,
            724.8097937533825,
            4.0e-16,
            3.0e-16,
        ),
        (
            0.3,
            2.0,
            1.7e308,
            0.0,
            -1419.4536737864564,
            4.0e-16,
            3.0e-16,
        ),
        (
            3.0,
            0.02,
            1e308,
            7.9595601663e-314,
            -720.9373454572694,
            4.0e-16,
            3.4e-16,
        ),
        (0.6, 0.4, 1.7e308, 0.0, -853.8007941678197, 4.0e-16, 3.0e-16),
        (
            100000.0,
            100000.0,
            1.21,
            5.725419642861101e-196,
            -449.5617623800159,
            5.0e-16,
            3.0e-16,
        ),
        (
            100000.0,
            300000.0,
            0.88,
            5.372748391947146e-129,
            -295.35213741380664,
            1.9e-15,
            3.0e-16,
        ),
        (
            300000.0,
            100000.0,
            1.13,
            4.961193353688238e-118,
            -270.10339466599737,
            4.0e-16,
            3.0e-16,
        ),
        (
            13000000.0,
            2100000.0,
            1.031,
            8.954351992009143e-180,
            -412.2731770687352,
            6.3e-16,
            3.0e-16,
        ),
        (
            13000000.0,
            2100000.0,
            0.9706,
            3.4432376923727768e-174,
            -399.41339396257666,
            1.6e-15,
            3.0e-16,
        ),
    ] {
        let d = fisher_snedecor(d1, d2);
        let density = || (d.pdf(x), d.ln_pdf(x));
        let label = format!("FisherSnedecor({d1}, {d2}) at {x}");
        check(label, &density, (pdf, ln_pdf), (error, ln_error));
    }
}

/// The densities of `Dirichlet` and `MultivariateStudent` (part 126) beyond the reference grid,
/// as [`more_densities_beyond_the_grid`].
#[test]
fn multivariate_densities_beyond_the_grid() {
    let dog = Watchdog::start("multivariate_densities_beyond_the_grid");
    for (alpha, x, pdf, ln_pdf, error, ln_error) in [
        (
            &[100000.0, 100000.0][..],
            &[0.5, 0.5][..],
            356.82437719980396,
            5.87724372012036,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[10000000000.0, 30000000000.0][..],
            &[0.25, 0.75][..],
            184263.54638304876,
            12.12412232910231,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1000000000000000.0, 1000000000000000.0][..],
            &[0.5, 0.5][..],
            35682482.32305542,
            17.39017043509059,
            6.1e-15,
            3.2e-16,
        ),
        (
            &[1000000.0, 1.0, 3000000.0][..],
            &[0.25, 1e-09, 0.75][..],
            7370541189.99238,
            22.72075697192963,
            1.9e-15,
            3.0e-16,
        ),
        (
            &[0.5, 0.25, 1e-300][..],
            &[0.5, 0.25, 0.25][..],
            3.051039054007253e-300,
            -689.6600456921655,
            5.3e-14,
            3.0e-16,
        ),
        (
            &[200.0, 180.0][..],
            &[0.5, 0.5][..],
            9.167713695441366,
            2.2156879308025337,
            6.8e-16,
            3.0e-16,
        ),
        (
            &[2.0, 3.0][..],
            &[1e-300, 0.9999999999999999][..],
            1.1999999999999998e-299,
            -688.2906212484257,
            5.3e-15,
            3.0e-16,
        ),
        (
            &[2.3, 0.7, 11.9][..],
            &[0.15, 0.05, 0.8][..],
            25.810898946714158,
            3.250796842520125,
            1.7e-15,
            4.9e-16,
        ),
        (
            &[733.1, 9131.7, 20.3][..],
            &[0.0753, 0.9223, 0.0024][..],
            78002.61528064522,
            11.264497634348677,
            7.6e-16,
            3.0e-16,
        ),
        (
            &[1300000.0, 21000.0, 330000.0, 7.1][..],
            &[0.7861, 0.0132, 0.2, 0.0007][..],
            0.0,
            -1106.0324669301663,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[3300000000000.0, 770000000000.0][..],
            &[0.81081, 0.18919][..],
            335.1096809377741,
            5.814457884023889,
            1.3e-15,
            3.7e-16,
        ),
        (
            &[1.1, 1.2, 1.3, 1.4, 1.5][..],
            &[0.1, 0.2, 0.3, 0.15, 0.25][..],
            43.86187294303016,
            3.7810454448374706,
            4.9e-16,
            3.0e-16,
        ),
        (
            &[1.0, 1.0, 2.0][..],
            &[0.2, 0.3, 0.5][..],
            3.0,
            1.0986122886681098,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[100000.0, 100000.0][..],
            &[0.53, 0.47][..],
            8.431546596756013e-155,
            -354.7687091954558,
            1.2e-15,
            3.0e-16,
        ),
        (
            &[310000.0, 170000.0, 23000.0][..],
            &[0.64, 0.32, 0.04][..],
            1.4520959622403753e-285,
            -655.863743499387,
            5.3e-15,
            3.0e-16,
        ),
        (
            &[1300000.0, 2100000.0][..],
            &[0.394, 0.606][..],
            0.0,
            -961.9845712111082,
            4.0e-16,
            3.0e-16,
        ),
    ] {
        let d = Dirichlet::new(alpha.to_vec()).expect("valid parameters");
        let x = DVector::from_row_slice(x);
        let got = dog.time(|| (d.pdf(&x), d.ln_pdf(&x)));
        let label = format!("{d:?}");
        assert_density(&label, got, (pdf, ln_pdf), (error, ln_error));
    }
    for (scale, freedom, x, pdf, ln_pdf, error, ln_error) in [
        (
            &[1.0, 0.5, 0.5, 2.0][..],
            1000000.0,
            &[0.0, 0.0][..],
            0.12030982838508354,
            -2.1176849603770567,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.5, 2.0][..],
            10000000000.0,
            &[0.5, -1.0][..],
            0.06794114033915397,
            -2.6891135318872608,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.5, 2.0][..],
            1000000000000000.0,
            &[3.0, 4.0][..],
            0.00022410424249206523,
            -8.403399246091315,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.5, 2.0][..],
            0.001,
            &[1.0, 1.0][..],
            0.00010480937541216654,
            -9.163367330038886,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.5, 2.0][..],
            2.5,
            &[1e200, 10000000000.0][..],
            0.0,
            -2072.6830601417064,
            4.0e-16,
            3.7e-16,
        ),
        (
            &[4.0][..],
            1000000000000000.0,
            &[1.0][..],
            0.17603266338214968,
            -1.7370857137646185,
            7.4e-16,
            4.4e-16,
        ),
        (
            &[1.0][..],
            3.0,
            &[1e-200][..],
            0.36755259694786135,
            -1.0008888496235098,
            4.0e-16,
            3.6e-16,
        ),
        (
            &[1.0][..],
            1e-18,
            &[2.0][..],
            2.5e-19,
            -42.832826035012715,
            2.5e-15,
            3.0e-16,
        ),
        (
            &[1.0][..],
            1e-300,
            &[1e100][..],
            0.0,
            -921.7271843781782,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0][..],
            1e-300,
            &[3.0][..],
            1.6666666666666667e-301,
            -692.5672873674417,
            3.2e-14,
            3.0e-16,
        ),
        (
            &[1e-200, 5e-201, 5e-201, 2e-200][..],
            4.0,
            &[1e-101, 2e-101][..],
            1.1827072251341712e199,
            458.3822395750882,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.25, 0.5, 1.0, 0.5, 0.25, 0.5, 1.0][..],
            10000000000.0,
            &[0.1, 0.2, 0.3][..],
            0.0807982320900833,
            -2.5158001937676864,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.25, 0.5, 1.0, 0.5, 0.25, 0.5, 1.0][..],
            0.1,
            &[1.0, 2.0, 3.0][..],
            0.0003005747429076051,
            -8.109814106438924,
            1.9e-15,
            3.0e-16,
        ),
        (
            &[4.0, 2.0, -1.0, 2.0, 5.0, 0.5, -1.0, 0.5, 3.0][..],
            3.7,
            &[0.5, -1.0, 2.0][..],
            0.0017789731883206621,
            -6.331718941620183,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[4.0, 2.0, -1.0, 2.0, 5.0, 0.5, -1.0, 0.5, 3.0][..],
            41.3,
            &[7.5, -9.0, 2.0][..],
            1.1988627187133255e-12,
            -27.449647742924363,
            4.1e-15,
            3.0e-16,
        ),
        (
            &[4.0, 2.0, -1.0, 2.0, 5.0, 0.5, -1.0, 0.5, 3.0][..],
            20011.7,
            &[0.5, -1.0, 2.0][..],
            0.002438984130969654,
            -6.016173666137026,
            9.7e-16,
            3.0e-16,
        ),
        (
            &[
                2.0, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 2.0,
            ][..],
            5.3,
            &[0.3, -0.7, 1.1, 2.9][..],
            0.00038281056960679985,
            -7.86797028746363,
            2.5e-15,
            3.6e-16,
        ),
        (
            &[
                2.0, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 2.0,
            ][..],
            811.9,
            &[0.3, -0.7, 1.1, 2.9][..],
            0.0004946102259076201,
            -7.6117405279842965,
            1.4e-15,
            3.5e-16,
        ),
        (
            &[
                2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3,
                0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0,
            ][..],
            0.9,
            &[0.3, -0.7, 1.1, 2.9, 0.2][..],
            4.872927150106029e-05,
            -9.929230650921813,
            8.5e-16,
            3.0e-16,
        ),
        (
            &[
                2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3,
                0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0,
            ][..],
            12.7,
            &[0.3, -0.7, 1.1, 2.9, 0.2][..],
            0.00012095569100714188,
            -9.020086269455094,
            3.6e-15,
            3.0e-16,
        ),
        (
            &[
                2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3,
                0.3, 0.3, 2.0, 0.3, 0.3, 0.3, 0.3, 0.3, 2.0,
            ][..],
            100000000.0,
            &[0.3, -0.7, 1.1, 2.9, 0.2][..],
            0.00014322015887224698,
            -8.85112753909796,
            9.3e-16,
            3.0e-16,
        ),
        (
            &[3.0][..],
            1.0,
            &[1e160][..],
            5.514e-321,
            -737.42265349961,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1e-300][..],
            2.0,
            &[1e-150][..],
            1.9245008972987526e149,
            343.7398455161047,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.5, 2.0][..],
            1e308,
            &[1.0, 2.0][..],
            0.03836759318252469,
            -3.2605421032341995,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.25, 0.5, 1.0, 0.5, 0.25, 0.5, 1.0][..],
            100.1,
            &[1000.0, 30.0, -400.0][..],
            2.0724521314192285e-217,
            -498.93223266897064,
            5.6e-14,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.25, 0.5, 1.0, 0.5, 0.25, 0.5, 1.0][..],
            57.3,
            &[10000.0, 2.0, 1.0][..],
            9.492049285210683e-194,
            -444.45105350999546,
            1.8e-14,
            3.0e-16,
        ),
        (
            &[1.0, 0.5, 0.5, 2.0][..],
            3.0,
            &[1e200, 1e200][..],
            0.0,
            -2302.290075714314,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0, 0.0, 0.0, 1.0][..],
            2.5,
            &[1e-200, 2e-200][..],
            0.15915494309189535,
            -1.8378770664093456,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[
                1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
            ][..],
            1e-310,
            &[1.0, 2.0, 3.0, 4.0][..],
            5.628954645e-315,
            -723.5863805437373,
            4.0e-16,
            5.2e-16,
        ),
        (
            &[
                1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0,
            ][..],
            1e-310,
            &[1.0, 2.0, 3.0, 4.0, 5.0][..],
            1.6936544e-316,
            -727.0900008159458,
            4.0e-16,
            5.3e-16,
        ),
        (
            &[
                1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0,
                0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.0, 1.0,
            ][..],
            1e-320,
            &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0][..],
            0.0,
            -753.7940090680727,
            4.0e-16,
            5.9e-16,
        ),
        (
            &[1.0][..],
            1e-310,
            &[3.0][..],
            1.6666666666666e-311,
            -715.5931382973822,
            4.0e-16,
            3.0e-16,
        ),
        (
            &[1.0][..],
            100.1,
            &[1000.0][..],
            2.6276686818160507e-203,
            -466.45867685748505,
            3.4e-14,
            3.0e-16,
        ),
        (
            &[1.0, 0.0, 0.0, 1.0][..],
            1e-300,
            &[1e-150, 2e-150][..],
            0.026525823848649224,
            -3.6296365356374003,
            4.7e-16,
            3.0e-16,
        ),
    ] {
        let d = MultivariateStudent::new(vec![0.0; x.len()], scale.to_vec(), freedom)
            .expect("valid parameters");
        let x = DVector::from_row_slice(x);
        let got = dog.time(|| (d.pdf(&x), d.ln_pdf(&x)));
        let label = format!("{d:?}");
        assert_density(&label, got, (pdf, ln_pdf), (error, ln_error));
    }
    // Many independent variables of one variance, all at the same x.
    for (dim, variance, freedom, x, pdf, ln_pdf, error, ln_error) in [
        (
            60,
            1.0,
            1.7,
            0.5,
            5.1935129359962745e-21,
            -46.706876618387234,
            1.9e-14,
            6.4e-16,
        ),
        (
            61,
            1.0,
            1.7,
            0.5,
            2.489357098954997e-21,
            -47.44226246892671,
            6.3e-16,
            3.0e-16,
        ),
        (
            100,
            0.0001,
            4.0,
            0.01,
            4.48268015997277e137,
            316.95437885772486,
            7.4e-15,
            3.0e-16,
        ),
        (
            101,
            0.0001,
            3.3,
            0.01,
            9.753619322495564e138,
            320.0343812618694,
            5.6e-15,
            3.0e-16,
        ),
        (
            180,
            1.0,
            10000000.0,
            0.1,
            5.933182149870719e-73,
            -166.30815110061891,
            6.1e-15,
            3.0e-16,
        ),
        (
            150,
            100.0,
            2.5,
            3.0,
            2.0136946215243492e-169,
            -388.43690956103694,
            7.4e-15,
            3.1e-16,
        ),
        (
            33,
            1.0,
            3e-304,
            0.2,
            4.998224087161695e-302,
            -693.7716154174276,
            4.7e-12,
            9.0e-15,
        ),
    ] {
        let scale = DMatrix::from_diagonal_element(dim, dim, variance);
        let d = MultivariateStudent::new_from_nalgebra(DVector::zeros(dim), scale, freedom)
            .expect("valid parameters");
        let x = DVector::from_element(dim, x);
        let got = dog.time(|| (d.pdf(&x), d.ln_pdf(&x)));
        let label = format!("{dim} variables of variance {variance}, freedom {freedom}");
        assert_density(&label, got, (pdf, ln_pdf), (error, ln_error));
    }
    // nalgebra's fixed-size types, and a location: the same density.
    let location = SVector::from([0.5, -1.0]);
    let scale = nalgebra::Matrix2::new(1.0, 0.5, 0.5, 2.0);
    let d = MultivariateStudent::new_from_nalgebra(location, scale, 1e10).expect("valid");
    let x = SVector::from([1.0, -2.0]);
    assert_density(
        "fixed size",
        (d.pdf(&x), d.ln_pdf(&x)),
        (0.067_941_140_339_153_97, -2.689_113_531_887_260_8),
        (4e-16, 4e-16),
    );
    let d = Dirichlet::new_from_nalgebra(SVector::from([200.0, 180.0])).expect("valid");
    let x = SVector::from([0.5, 0.5]);
    assert_density(
        "fixed size",
        (d.pdf(&x), d.ln_pdf(&x)),
        (9.167_713_695_441_366, 2.215_687_930_802_533_7),
        (7e-16, 4e-16),
    );
}

/// What part 126 leaves as it was in these densities: the values at the ends of the support and
/// outside it bit for bit, and those at ordinary numbers to within a few ulps.
#[test]
fn more_densities_agree_with_statrs() {
    use statrs::distribution as up;
    let (inf, nan) = (f64::INFINITY, f64::NAN);

    macro_rules! agree {
        ($name:ident, ($($arg:expr),*), $finding_289:expr) => {{
            let fix = $name::new($($arg),*).expect("valid parameters");
            let up = up::$name::new($($arg),*).expect("valid parameters");
            let same = |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
            for x in [-inf, -1.0, -5e-324, -0.0, 0.0, inf] {
                // statrs is wrong at 0; `densities_at_zero` has the right values.
                if $finding_289 && x == 0.0 {
                    continue;
                }
                let (new, old) = ([fix.pdf(x), fix.ln_pdf(x)], [up.pdf(x), up.ln_pdf(x)]);
                let equal = same(new[0], old[0]) && same(new[1], old[1]);
                assert!(equal, "{fix:?} at {x}: {new:?}, not {old:?}");
            }
            assert!(fix.pdf(nan).is_nan() && fix.ln_pdf(nan).is_nan(), "{fix:?} at NaN");
            for x in [0.2, 0.9, 1.0, 1.3, 4.0] {
                let want = (up.pdf(x), up.ln_pdf(x));
                let label = format!("{fix:?} at {x}");
                // statrs's own `ln_gamma` costs up to 1e-13 here.
                assert_density(&label, (fix.pdf(x), fix.ln_pdf(x)), want, (2e-13, 2e-13));
            }
        }};
    }
    for rate in [0.3, 1.0, 7.0] {
        agree!(Exp, (rate), false);
    }
    for (a, b) in [(0.4, 1.0), (1.0, 1.0), (3.7, 2.1), (12.0, 9.0)] {
        agree!(InverseGamma, (a, b), false);
        agree!(FisherSnedecor, (a, b), a <= 2.0);
    }
    for k in [1, 2, 3, 9] {
        agree!(Chi, (k), k == 1);
    }
}

/// The constructor of `Dirichlet` and what its density refuses: statrs's errors and panics.
#[test]
fn dirichlet_agrees_with_statrs() {
    use statrs::distribution::Dirichlet as Up;
    use std::panic::{AssertUnwindSafe, catch_unwind};
    for alpha in [
        vec![],
        vec![1.0],
        vec![1.0, 0.0],
        vec![1.0, -2.0],
        vec![1.0, f64::NAN],
        vec![f64::INFINITY, 1.0],
    ] {
        let (new, old) = (Dirichlet::new(alpha.clone()), Up::new(alpha));
        assert_eq!(new.expect_err("invalid"), old.expect_err("invalid"));
    }
    let alpha = vec![1.5, 2.0, 0.7];
    let new = Dirichlet::new(alpha.clone()).expect("valid");
    let old = Up::new(alpha).expect("valid");
    for x in [
        &[0.2, 0.3, 0.5][..],
        &[0.2, 0.300_05, 0.5],
        &[0.98, 0.01, 0.01],
    ] {
        let x = DVector::from_row_slice(x);
        let want = (old.pdf(&x), old.ln_pdf(&x));
        assert_density(
            "ordinary numbers",
            (new.pdf(&x), new.ln_pdf(&x)),
            want,
            (2e-14, 2e-14),
        );
    }
    // Another length, values outside (0, 1), and a sum that is not 1.
    for x in [
        &[0.5, 0.5][..],
        &[0.0, 0.5, 0.5],
        &[1.0, 0.5, 0.5],
        &[-0.5, 1.0, 0.5],
        &[0.2, 0.301, 0.5],
        &[0.2, 0.299, 0.5],
    ] {
        let x = DVector::from_row_slice(x);
        for refused in [
            catch_unwind(AssertUnwindSafe(|| new.ln_pdf(&x))),
            catch_unwind(AssertUnwindSafe(|| new.pdf(&x))),
            catch_unwind(AssertUnwindSafe(|| old.ln_pdf(&x))),
        ] {
            assert!(refused.is_err(), "{x}: {refused:?}");
        }
    }
}

/// The variance of the multivariate t distribution (part 126) at both ends of the range.
#[test]
fn multivariate_t_variance_beyond_the_grid() {
    let variance = |scale: f64, freedom: f64| {
        let cov = vec![scale, 0.0, 0.0, scale / 4.0];
        let d = MultivariateStudent::new(vec![0.0; 2], cov, freedom).expect("valid parameters");
        d.variance().map(|v| (v[(0, 0)], v[(0, 1)], v[(1, 1)]))
    };
    for (scale, freedom, want) in [
        (1.0, 5.0, 1.666_666_666_666_666_7),
        (1.0, f64::INFINITY, 1.0),
        (3.0, f64::MAX, 3.0),
        (1e300, 1e10, 1.000_000_000_2e300),
        (1e300, 3.0, 3e300),
        (1e-300, 1e10, 1.000_000_000_2e-300),
    ] {
        let label = format!("scale {scale:e}, freedom {freedom:e}");
        let (first, covariance, second) = variance(scale, freedom).expect("freedom > 2");
        assert_close(&label, first, want, 4e-16);
        assert_close(&label, second, want / 4.0, 4e-16);
        assert_eq!(covariance.to_bits(), 0);
    }
    assert_eq!((variance(1.0, 2.0), variance(1.0, 0.5)), (None, None));
}

/// The harmonic mean (part 126) of long samples, of sizes whose reciprocals overflow, and what
/// it answers for data without one, as statrs.
#[test]
fn harmonic_mean_beyond_the_grid() {
    for v in [3.0, 0.1, 1e300, 1e-300, 5e-324, f64::MIN_POSITIVE, f64::MAX] {
        assert_close("equal values", vec![v; 200_000].harmonic_mean(), v, 3e-16);
    }
    for (x, want) in [
        (&[1.0, 2.0, 4.0][..], 1.714_285_714_285_714_3),
        (&[0.25, 3.0, 70.0], 0.690_032_858_707_557_5),
        (&[1e-309, 2e-309], 1.333_333_333_333_333e-309),
        (&[1e-300, 1e300], 2e-300),
        (&[f64::MAX, 1.0], 2.0),
        (&[0.999, 1.001, 1e-5], 2.999_940_001_139_978_6e-5),
        (&[f64::INFINITY, 4.0], 8.0),
    ] {
        // A subnormal answer is right to its last place.
        assert_close("sizes", x.harmonic_mean(), want, 4e-16 + 5e-324 / want);
    }
    for x in [
        &[][..],
        &[0.0, 3.0],
        &[-0.0, 3.0],
        &[3.0, -1.0],
        &[f64::NAN, 1.0],
        &[f64::INFINITY],
        &[0.0, f64::INFINITY],
    ] {
        let (new, old) = (
            x.harmonic_mean(),
            statrs::statistics::Statistics::harmonic_mean(x),
        );
        assert!(
            new.to_bits() == old.to_bits() || (new.is_nan() && old.is_nan()),
            "{x:?}: {new:e}, not {old:e}"
        );
    }
}
