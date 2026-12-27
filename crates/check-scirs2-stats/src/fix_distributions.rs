//! The densities, tails, quantiles and moments of `scirs2_stats_fix` (the fourth patch in
//! `fixes/scirs2-stats/`) on the datasets of scirs2-stats, by group with the bound of its errors.

use harness::{Check, Dataset, FunctionResult, Outcome, Point, workspace_root};
use scirs2_stats::error::StatsResult;
use scirs2_stats_fix::distributions::beta::Beta;
use scirs2_stats_fix::distributions::chi_square::ChiSquare;
use scirs2_stats_fix::distributions::f::F;
use scirs2_stats_fix::distributions::gamma::Gamma;
use scirs2_stats_fix::distributions::multivariate::normal::MultivariateNormal;
use scirs2_stats_fix::distributions::student_t::StudentT;
use scirs2_stats_fix::traits::{ContinuousCDF, ContinuousDistribution, Distribution};

use crate::verify::{User, blocks, raw_moment, scalar, two_moments};

fn gamma(p: &Point, f: impl Fn(Gamma<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(Gamma::new(p.scalar("a"), 1.0, 0.0).and_then(f))
}

fn beta(p: &Point, f: impl Fn(Beta<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(Beta::new(p.scalar("a"), p.scalar("b"), 0.0, 1.0).and_then(f))
}

fn chi_square(df: f64, f: impl Fn(ChiSquare<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(ChiSquare::new(df, 0.0, 1.0).and_then(f))
}

fn fisher(p: &Point, f: impl Fn(F<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(F::new(p.scalar("d1"), p.scalar("d2"), 0.0, 1.0).and_then(f))
}

fn student(p: &Point, f: impl Fn(StudentT<f64>) -> StatsResult<f64>) -> Outcome {
    scalar(StudentT::new(p.scalar("df"), 0.0, 1.0).and_then(f))
}

/// The densities, with their worst error rounded up as the bound; the tolerance is 2e-13.
pub(crate) fn densities() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::distributions::student_t::StudentT::pdf",
            dataset: "t_pdf",
            expected: &[],
        }
        .run(|p| scalar(StudentT::new(p.scalar("df"), 0.0, 1.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::gamma::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[],
        }
        .run(|p| gamma(p, |d| Ok(d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::chi_square::ChiSquare::pdf",
            dataset: "chi2_pdf",
            expected: &[],
        }
        .run(|p| chi_square(p.scalar("df"), |d| Ok(d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::beta::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[],
        }
        .run(|p| beta(p, |d| Ok(d.pdf(p.scalar("x"))))),
    ];
    (8e-14, results)
}

/// The density of the F distribution, with more rounding errors of its arguments; the tolerance is 2e-13.
pub(crate) fn density_of_f() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::distributions::f::F::pdf",
            dataset: "f_pdf",
            expected: &[],
        }
        .run(|p| fisher(p, |d| Ok(d.pdf(p.scalar("x"))))),
    ];
    (1.1e-13, results)
}

/// The tails of the beta, gamma and F distributions; the tolerances are 5e-13 and, for F, 1e-12.
pub(crate) fn tails() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::distributions::beta::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[],
        }
        .run(|p| beta(p, |d| Ok(d.cdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::beta::Beta::sf",
            dataset: "beta_sf",
            expected: &[],
        }
        .run(|p| beta(p, |d| Ok(d.sf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::gamma::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| gamma(p, |d| Ok(d.cdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::gamma::Gamma::sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| gamma(p, |d| Ok(d.sf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::f::F::cdf",
            dataset: "f_cdf",
            expected: &[],
        }
        .run(|p| fisher(p, |d| Ok(d.cdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats_fix::distributions::f::F::sf",
            dataset: "f_sf",
            expected: &[],
        }
        .run(|p| fisher(p, |d| Ok(d.sf(p.scalar("x"))))),
    ];
    (5e-14, results)
}

/// The quantiles; the tolerance is 2e-13.
pub(crate) fn quantiles() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::distributions::gamma::Gamma::ppf",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| gamma(p, |d| d.ppf(p.scalar("p")))),
        Check {
            function: "scirs2_stats_fix::distributions::gamma::Gamma::isf",
            dataset: "gamma_isf",
            expected: &[],
        }
        .run(|p| gamma(p, |d| d.isf(p.scalar("q")))),
        Check {
            function: "scirs2_stats_fix::distributions::chi_square::ChiSquare, ContinuousDistribution::ppf (half of it, at df = 2a)",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| chi_square(2.0 * p.scalar("a"), |d| Ok(d.ppf(p.scalar("p"))? / 2.0))),
        Check {
            function: "scirs2_stats_fix::distributions::chi_square::ChiSquare, ContinuousCDF::isf",
            dataset: "chi2_isf",
            expected: &[],
        }
        .run(|p| chi_square(p.scalar("df"), |d| d.isf(p.scalar("q")))),
        Check {
            function: "scirs2_stats_fix::distributions::beta::Beta::ppf",
            dataset: "betaincinv",
            expected: &[],
        }
        .run(|p| beta(p, |d| d.ppf(p.scalar("p")))),
        Check {
            function: "scirs2_stats_fix::distributions::beta::Beta, ContinuousCDF::isf",
            dataset: "beta_isf",
            expected: &[],
        }
        .run(|p| beta(p, |d| d.isf(p.scalar("q")))),
        Check {
            function: "scirs2_stats_fix::traits::ContinuousDistribution::ppf (the default)",
            dataset: "rv_continuous_ppf",
            expected: &[],
        }
        .run(|p| scalar(ContinuousDistribution::ppf(&User::new(p), p.scalar("p")))),
        Check {
            function: "scirs2_stats_fix::traits::ContinuousCDF::isf (the default)",
            dataset: "rv_continuous_ppf",
            expected: &[],
        }
        .run_on(upper_half(), |p| scalar(User::new(p).isf(1.0 - p.scalar("p")))),
        Check {
            function: "scirs2_stats_fix::distributions::f::F::ppf",
            dataset: "f_ppf",
            expected: &[],
        }
        .run(|p| fisher(p, |d| d.ppf(p.scalar("p")))),
        Check {
            function: "scirs2_stats_fix::distributions::student_t::StudentT, ContinuousDistribution::ppf",
            dataset: "t_ppf",
            expected: &[],
        }
        .run(|p| student(p, |d| ContinuousDistribution::ppf(&d, p.scalar("p")))),
        Check {
            function: "scirs2_stats_fix::distributions::student_t::StudentT::isf",
            dataset: "t_isf",
            expected: &[],
        }
        .run(|p| student(p, |d| d.isf(p.scalar("q")))),
    ];
    (1.4e-13, results)
}

/// The points in the upper half, where 1 - p is exact.
fn upper_half() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "rv_continuous_ppf").expect("points");
    data.points.retain(|p| p.scalar("p") > 0.5);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the {} points with p > 1/2, at q = 1 - p. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The user's distribution, for the fix's traits: what `rv_continuous` is told, F, 1 - F and the support.
impl ContinuousDistribution<f64> for User {
    fn pdf(&self, _x: f64) -> f64 {
        f64::NAN
    }

    fn cdf(&self, x: f64) -> f64 {
        self.counted().cdf(x)
    }

    fn upper_tail(&self, x: f64) -> f64 {
        self.counted().sf(x)
    }

    fn support(&self) -> (Option<f64>, Option<f64>) {
        let (low, high) = self.counted().support();
        (Some(low), Some(high))
    }
}

impl ContinuousCDF<f64> for User {}

/// The moments of Student's t and the multivariate normal distribution; the tolerance is 1e-13.
pub(crate) fn moments() -> (f64, Vec<FunctionResult>) {
    // The logarithm of a density that is a normal number.
    let mut dense = Dataset::load(&workspace_root(), "multivariate_normal_logpdf").expect("points");
    dense.points.retain(|p| p.mpmath["y"][0].abs() < 700.0);
    dense.header.points = dense.points.len();
    let results = vec![
        Check {
            function: "scirs2_stats_fix::distributions::student_t::StudentT, mean and var",
            dataset: "t_moment",
            expected: &[],
        }
        .run_on(two_moments("t_moment"), |p| {
            let d = StudentT::new(p.scalar("df"), p.scalar("loc"), p.scalar("scale"));
            raw_moment(p, d.map(|d| (d.mean(), d.var())))
        }),
        Check {
            function: "scirs2_stats_fix::distributions::multivariate::normal::MultivariateNormal::logpdf",
            dataset: "multivariate_normal_logpdf",
            expected: &[],
        }
        .run(mvn_logpdf),
        Check {
            function: "scirs2_stats_fix::distributions::multivariate::normal::MultivariateNormal::pdf (its logarithm)",
            dataset: "multivariate_normal_logpdf",
            expected: &[],
        }
        .run_on(dense, |p| {
            let (x, mean, cov) = blocks(p);
            scalar(MultivariateNormal::new(mean, cov).map(|d| d.pdf(&x).ln()))
        }),
    ];
    (3e-15, results)
}

/// The multivariate normal distribution next to a singular covariance matrix; the tolerance is 2e-10.
pub(crate) fn nearly_singular() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::distributions::multivariate::normal::MultivariateNormal::logpdf",
            dataset: "multivariate_normal_logpdf_near",
            expected: &[],
        }
        .run(mvn_logpdf),
    ];
    (1e-11, results)
}

fn mvn_logpdf(p: &Point) -> Outcome {
    let (x, mean, cov) = blocks(p);
    scalar(MultivariateNormal::new(mean, cov).map(|d| d.logpdf(&x)))
}

/// Where the datasets do not go: other locations and scales, the ends of the support and what lies beyond
/// them, NaN, probabilities outside [0, 1], single precision and parameters that are refused.
mod elsewhere {
    #![expect(clippy::float_cmp, reason = "exact results are meant")]

    use super::{Beta, ChiSquare, Gamma, MultivariateNormal, StudentT, User};
    use scirs2_core::ndarray::{Array2, array};
    use scirs2_stats::distributions as release;
    use scirs2_stats::error::StatsResult;
    use scirs2_stats_fix::distributions::f::F;
    use scirs2_stats_fix::traits::{ContinuousCDF, ContinuousDistribution, Distribution};
    use std::cell::Cell;

    const NAN: f64 = f64::NAN;
    const INFINITY: f64 = f64::INFINITY;

    #[track_caller]
    fn close(got: f64, want: f64) {
        assert!((got - want).abs() <= 1e-14 * want.abs(), "{got:e} {want:e}");
    }

    #[track_caller]
    fn same(got: f64, want: f64) {
        assert!(
            got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()),
            "{got:e} {want:e}"
        );
    }

    /// A distribution's pdf, cdf, sf, ppf and isf through the traits.
    fn at<D: ContinuousCDF<f64>>(d: &D, x: f64, p: f64) -> [f64; 5] {
        [
            ContinuousDistribution::pdf(d, x),
            ContinuousDistribution::cdf(d, x),
            ContinuousCDF::sf(d, x),
            ContinuousDistribution::ppf(d, p).expect("a quantile"),
            ContinuousCDF::isf(d, p).expect("a quantile"),
        ]
    }

    /// Reference values: mpmath with 50 digits.
    #[test]
    fn location_and_scale() {
        let d = Beta::new(2.5, 1.5, -1.0, 4.0).expect("a distribution");
        let want = [
            0.05263554991847405,
            0.010738664835640682,
            0.9892613351643593,
            1.0379896497133652,
            2.080673264149235,
        ];
        at(&d, -0.5, 0.3)
            .into_iter()
            .zip(want)
            .for_each(|(got, want)| close(got, want));
        let d = ChiSquare::new(3.0, 1.0, 2.0).expect("a distribution");
        let want = [
            0.11539974210409144,
            0.3177296696637874,
            0.6822703303362125,
            3.847304486070559,
            8.329741566340635,
        ];
        at(&d, 4.0, 0.3)
            .into_iter()
            .zip(want)
            .for_each(|(got, want)| close(got, want));
        let d = Gamma::new(2.5, 2.0, 1.0).expect("a distribution");
        close(d.pdf(4.0), 0.15418032980376928);
        close(d.cdf(4.0), 0.3000141641213725);
        close(d.sf(4.0), 0.6999858358786275);
        close(d.ppf(0.3).expect("a quantile"), 3.999908132759906);
        close(d.isf(0.3).expect("a quantile"), 7.064429984154905);
        let d = F::new(5.0, 3.5, 1.0, 2.0).expect("a distribution");
        close(d.pdf(4.0), 0.11696280814272222);
        close(d.cdf(4.0), 0.6266131055409241);
        close(d.sf(4.0), 0.3733868944590759);
        close(d.ppf(0.3).expect("a quantile"), 2.2354869221764813);
        let d = StudentT::new(3.0, 1.0, 2.0).expect("a distribution");
        for (p, want) in [(0.3, -0.16877945487963741), (0.8, 2.956944624726609)] {
            close(
                ContinuousDistribution::ppf(&d, p).expect("a quantile"),
                want,
            );
        }
        close(
            ContinuousCDF::isf(&d, 0.3).expect("a quantile"),
            2.1687794548796373,
        );
        close(d.pdf(4.0), 0.06000858725679369);
        close(d.pdf(-2.0), 0.06000858725679369);
        assert_eq!([d.mean(), d.var(), d.std()], [1.0, 12.0, 12f64.sqrt()]);
    }

    #[test]
    fn ends_of_the_support_and_beyond() {
        let d = Beta::new(2.5, 1.5, -1.0, 4.0).expect("a distribution");
        for (x, cdf) in [(-2.0, 0.0), (-1.0, 0.0), (3.0, 1.0), (3.5, 1.0), (NAN, NAN)] {
            let [pdf, below, beyond, ..] = at(&d, x, 0.5);
            same(pdf, if x.is_nan() { NAN } else { 0.0 });
            same(below, cdf);
            same(beyond, 1.0 - cdf);
        }
        // The densities that do not vanish at the ends, by the powers of 0.
        for (a, b, low, high) in [
            (1.0, 1.0, 0.25, 0.25),
            (1.0, 3.0, 0.75, 0.0),
            (3.0, 1.0, 0.0, 0.75),
            (0.5, 2.0, INFINITY, 0.0),
            (2.0, 0.5, 0.0, INFINITY),
        ] {
            let d = Beta::new(a, b, -1.0, 4.0).expect("a distribution");
            same(d.pdf(-1.0), low);
            same(d.pdf(3.0), high);
            same(d.pdf(-1.5), 0.0);
            same(d.pdf(3.5), 0.0);
            same(d.pdf(NAN), NAN);
        }
        for (df, low) in [(1.0, INFINITY), (2.0, 0.25), (3.0, 0.0)] {
            let d = ChiSquare::new(df, 1.0, 2.0).expect("a distribution");
            for (x, pdf, cdf) in [
                (0.5, 0.0, 0.0),
                (1.0, low, 0.0),
                (INFINITY, 0.0, 1.0),
                (NAN, NAN, NAN),
            ] {
                let [got, below, beyond, ..] = at(&d, x, 0.5);
                same(got, pdf);
                same(below, cdf);
                same(beyond, 1.0 - cdf);
            }
        }
        let d = Gamma::new(1.0, 2.0, 1.0).expect("a distribution");
        for (x, pdf, cdf) in [
            (0.5, 0.0, 0.0),
            (1.0, 0.5, 0.0),
            (INFINITY, 0.0, 1.0),
            (NAN, NAN, NAN),
        ] {
            same(d.pdf(x), pdf);
            same(d.cdf(x), cdf);
            same(d.sf(x), 1.0 - cdf);
        }
        for (d1, low) in [(1.0, INFINITY), (2.0, 0.5), (3.0, 0.0)] {
            let d = F::new(d1, 3.5, 1.0, 2.0).expect("a distribution");
            for (x, pdf, cdf) in [
                (0.5, 0.0, 0.0),
                (1.0, low, 0.0),
                (INFINITY, 0.0, 1.0),
                (NAN, NAN, NAN),
            ] {
                same(d.pdf(x), pdf);
                same(d.cdf(x), cdf);
                same(d.sf(x), 1.0 - cdf);
            }
        }
        let d = StudentT::new(3.0, 1.0, 2.0).expect("a distribution");
        for (x, pdf) in [(INFINITY, 0.0), (-INFINITY, 0.0), (NAN, NAN)] {
            same(d.pdf(x), pdf);
        }
    }

    /// Where the degrees of freedom times x is no normal double, but the tails are ordinary numbers.
    #[test]
    fn f_at_the_ends_of_the_doubles() {
        for (x, d1, d2, cdf, sf) in [
            (
                5e-324,
                0.01,
                3.0,
                0.023_572_851_536_427_744,
                0.976_427_148_463_572_3,
            ),
            (
                1e-300,
                0.01,
                3.0,
                0.030_827_847_199_403_875,
                0.969_172_152_800_596_1,
            ),
            (
                1e300,
                1e10,
                0.01,
                0.969_115_587_115_926,
                0.030_884_412_884_073_997,
            ),
            (
                1.5e308,
                2.0,
                0.01,
                0.971_970_561_765_426_7,
                0.028_029_438_234_573_25,
            ),
        ] {
            let d = F::new(d1, d2, 0.0, 1.0).expect("a distribution");
            close(d.cdf(x), cdf);
            close(d.sf(x), sf);
        }
        // One number of degrees of freedom without limit: a chi-square variable over its mean, or the inverse of one.
        for many in [1e300, INFINITY] {
            let d = F::new(1.0, many, 0.0, 1.0).expect("a distribution");
            close(d.cdf(1.5), 0.779_328_638_080_153_2);
            close(d.pdf(1.5), 0.153_866_322_805_455_26);
            let d = F::new(many, 7.0, 0.0, 1.0).expect("a distribution");
            close(d.sf(1.5), 0.299_434_078_455_234_4);
            close(d.pdf(1.5), 0.377_483_080_021_233_8);
            let d = F::new(3.0, many, 0.0, 1.0).expect("a distribution");
            close(d.ppf(0.5).expect("a quantile"), 0.788_657_961_458_446_1);
        }
        // Small quantiles keep every digit.
        for (d1, d2, x) in [
            (3.0, 4.0, 1.559_476_127_046_862e-167),
            (2.5, 6.0, 8.507_119_530_619_121e-201),
        ] {
            let d = F::new(d1, d2, 0.0, 1.0).expect("a distribution");
            close(d.ppf(1e-250).expect("a quantile"), x);
        }
        let t = StudentT::new(1.0, 0.0, 1.0).expect("a distribution");
        close(
            t.isf(1e-120).expect("a quantile"),
            3.183_098_861_837_907e119,
        );
        // The beta variable is 3e-315, with ten digits, and its odds times 1e12 are a normal number.
        let near = |got: f64, want: f64| assert!((got / want - 1.0).abs() < 1e-11, "{got:e}");
        let d = F::new(0.01, 1e10, 0.0, 1.0).expect("a distribution");
        near(d.ppf(0.03).expect("a quantile"), 2.994_890_789_609_332e-303);
        let d = F::new(1e10, 0.01, 0.0, 1.0).expect("a distribution");
        near(d.ppf(0.97).expect("a quantile"), 3.339_019_918_419_996e302);
        let d = F::new(0.01, 3.0, 0.0, 1.0).expect("a distribution");
        close(d.pdf(1e-300) / 1e296, 1.541_392_359_970_193_7);
        let d = F::new(1e10, 0.01, 0.0, 1.0).expect("a distribution");
        let height = d.pdf(1e300) / 1e-304 / 1.544_220_644_203_699_8_f64;
        assert!((height - 1.0).abs() < 3e-14, "{height:?}");
    }

    /// The probabilities 0 and 1 give the ends of the support, others outside [0, 1] an error.
    #[test]
    fn quantiles_at_the_ends() {
        type Quantile<'a> = &'a dyn Fn(f64) -> StatsResult<f64>;
        let beta = Beta::new(2.5, 1.5, -1.0, 4.0).expect("a distribution");
        let even = Beta::new(2.5, 2.5, -1.0, 4.0).expect("a distribution");
        let chi = ChiSquare::new(3.0, 1.0, 2.0).expect("a distribution");
        let gamma = Gamma::new(2.5, 2.0, 1.0).expect("a distribution");
        let t = StudentT::new(2.5, 1.0, 2.0).expect("a distribution");
        let limit = StudentT::new(INFINITY, 1.0, 2.0).expect("a distribution");
        let cases: [(Quantile, Quantile, f64, f64); 6] = [
            (&|p| beta.ppf(p), &|q| beta.isf(q), -1.0, 3.0),
            (&|p| even.ppf(p), &|q| even.isf(q), -1.0, 3.0),
            (&|p| chi.ppf(p), &|q| chi.isf(q), 1.0, INFINITY),
            (&|p| gamma.ppf(p), &|q| gamma.isf(q), 1.0, INFINITY),
            (
                &|p| ContinuousDistribution::ppf(&t, p),
                &|q| t.isf(q),
                -INFINITY,
                INFINITY,
            ),
            (
                &|p| ContinuousDistribution::ppf(&limit, p),
                &|q| limit.isf(q),
                -INFINITY,
                INFINITY,
            ),
        ];
        for (ppf, isf, low, high) in cases {
            for (f, at_zero, at_one) in [(ppf, low, high), (isf, high, low)] {
                same(f(0.0).expect("a quantile"), at_zero);
                same(f(1.0).expect("a quantile"), at_one);
                same(f(NAN).expect("no error, as in the release"), NAN);
                for p in [-1e-300, 1.0 + 1e-15] {
                    let e = f(p).expect_err("no probability").to_string();
                    assert!(e.contains("Probability must be between 0 and 1"), "{e}");
                }
            }
        }
        same(even.ppf(0.5).expect("a quantile"), 1.0);
        same(
            ContinuousDistribution::ppf(&t, 0.5).expect("a quantile"),
            1.0,
        );
        // The normal distribution's: mpmath
        close(
            ContinuousDistribution::ppf(&limit, 0.3).expect("a quantile"),
            1.0 - 2.0 * 0.5244005127080408,
        );
        let f = F::new(5.0, 3.5, 1.0, 2.0).expect("a distribution");
        for (p, want) in [(0.0, 1.0), (1.0, INFINITY), (NAN, NAN)] {
            same(f.ppf(p).expect("a quantile"), want);
        }
        for p in [-1e-300, 1.0 + 1e-15] {
            let e = f.ppf(p).expect_err("no probability").to_string();
            assert!(e.contains("Probability must be between 0 and 1"), "{e}");
        }
    }

    /// The numbers of single precision that are next to the values in double precision.
    #[test]
    #[expect(clippy::cast_possible_truncation, reason = "rounding is meant")]
    fn single_precision() {
        let near = |got: f32, want: f64| {
            assert!((got / want as f32 - 1.0).abs() < 3e-7, "{got:e} {want:e}");
        };
        let (x, p) = (0.015_625_f32, 0.001_f32);
        let (wide, q) = (f64::from(x), f64::from(p));
        let (d, w) = (
            Beta::new(2.5f32, 1.5, 0.0, 1.0).expect("a distribution"),
            Beta::new(2.5f64, 1.5, 0.0, 1.0).expect("a distribution"),
        );
        near(d.pdf(x), w.pdf(wide));
        near(d.cdf(x), w.cdf(wide));
        near(d.sf(x), w.sf(wide));
        near(d.ppf(p).expect("a quantile"), w.ppf(q).expect("a quantile"));
        near(d.isf(p).expect("a quantile"), w.isf(q).expect("a quantile"));
        let (d, w) = (
            F::new(5.0f32, 3.5, 0.0, 1.0).expect("a distribution"),
            F::new(5.0f64, 3.5, 0.0, 1.0).expect("a distribution"),
        );
        near(d.pdf(x), w.pdf(wide));
        near(d.cdf(x), w.cdf(wide));
        near(d.sf(x), w.sf(wide));
        near(d.ppf(p).expect("a quantile"), w.ppf(q).expect("a quantile"));
        let (d, w) = (
            StudentT::new(3.0f32, 0.0, 1.0).expect("a distribution"),
            StudentT::new(3.0f64, 0.0, 1.0).expect("a distribution"),
        );
        let quantiles = |p, q| {
            let d = ContinuousDistribution::ppf(&d, p).expect("a quantile");
            (d, ContinuousDistribution::ppf(&w, q).expect("a quantile"))
        };
        let (got, want) = quantiles(p, q);
        near(got, want);
        near(d.isf(p).expect("a quantile"), -want);
        let (d, w) = (
            ChiSquare::new(3.0f32, 0.0, 1.0).expect("a distribution"),
            ChiSquare::new(3.0f64, 0.0, 1.0).expect("a distribution"),
        );
        near(d.pdf(x), w.pdf(wide));
        near(d.ppf(p).expect("a quantile"), w.ppf(q).expect("a quantile"));
        near(d.isf(p).expect("a quantile"), w.isf(q).expect("a quantile"));
        let (d, w) = (
            StudentT::new(3.0f32, 0.0, 1.0).expect("a distribution"),
            StudentT::new(3.0f64, 0.0, 1.0).expect("a distribution"),
        );
        near(d.pdf(x), w.pdf(wide));
        // The search ends at a neighbour here, too.
        near(
            ContinuousDistribution::ppf(&Line, 0.3f32).expect("a quantile"),
            0.3,
        );
        near(
            ContinuousDistribution::ppf(&Line, 1e-30f32).expect("a quantile"),
            1e-30,
        );
    }

    /// The uniform distribution on [0, 1], which does not give its support.
    struct Line;

    impl ContinuousDistribution<f32> for Line {
        fn pdf(&self, _x: f32) -> f32 {
            1.0
        }

        fn cdf(&self, x: f32) -> f32 {
            x.clamp(0.0, 1.0)
        }
    }

    impl ContinuousCDF<f32> for Line {}

    /// What a user's distribution gets without the two methods it can bring: no ends, and 1 - cdf.
    #[test]
    fn defaults_of_the_traits() {
        assert_eq!(Line.support(), (None, None));
        assert_eq!((Line.upper_tail(0.25), Line.sf(0.25)), (0.75, 0.75));
        for (p, x) in [(0.0, f32::NEG_INFINITY), (0.75, 0.75), (1.0, f32::INFINITY)] {
            assert_eq!(Line.ppf(p).expect("a quantile"), x);
            assert_eq!(Line.isf(1.0 - p).expect("a quantile"), x);
        }
        assert!(Line.ppf(f32::NAN).expect("a quantile").is_nan());
        assert!(Line.isf(f32::NAN).expect("a quantile").is_nan());
        for p in [-0.1, 1.1] {
            assert!(Line.ppf(p).is_err());
            let refused = Line.isf(p).expect_err("no probability").to_string();
            assert!(refused.contains("Probability must be in"), "{refused}");
        }
        // Small tails have all digits only where the distribution gives its own.
        let exact = f64::from(2).ln() * 50.0;
        let d = User::of(0.0, 1.0);
        close(
            ContinuousCDF::isf(&d, 0.5f64.powi(100)).expect("a quantile"),
            exact,
        );
    }

    /// A step: everything lies at one number, which the search has to find on its own.
    struct Step {
        at: f64,
        calls: Cell<u32>,
        support: (Option<f64>, Option<f64>),
    }

    impl Step {
        fn within(at: f64, support: (Option<f64>, Option<f64>)) -> Self {
            let calls = Cell::new(0);
            Self { at, calls, support }
        }
    }

    impl ContinuousDistribution<f64> for Step {
        fn pdf(&self, _x: f64) -> f64 {
            NAN
        }

        fn cdf(&self, x: f64) -> f64 {
            self.calls.set(self.calls.get() + 1);
            if x >= self.at { 1.0 } else { 0.0 }
        }

        fn support(&self) -> (Option<f64>, Option<f64>) {
            self.support
        }
    }

    impl ContinuousCDF<f64> for Step {}

    /// The search finds the number itself wherever it lies, in about as many steps as a number has bits.
    #[test]
    fn the_search_finds_every_number() {
        let least = f64::from_bits(1);
        for x in [
            0.0,
            least,
            1e-310,
            1e-300,
            1e-5,
            0.7,
            1.0,
            1.5,
            2.0,
            2.5,
            3.0,
            4.0,
            1e5,
            1e300,
            f64::MAX,
        ] {
            for x in [x, -x] {
                for upper in [false, true] {
                    let step = Step::within(x, (None, None));
                    let got = if upper {
                        step.isf(0.25)
                    } else {
                        step.ppf(0.25)
                    };
                    assert_eq!(got.expect("a number"), x);
                    let calls = step.calls.get();
                    assert!(calls < 1100, "{x:e}: {calls}");
                    if (1e-5..1e6).contains(&x.abs()) {
                        assert!(calls < 80, "{x:e}: {calls}");
                    }
                }
            }
        }
        // Nothing below infinity is reached.
        let step = Step::within(INFINITY, (None, None));
        same(step.ppf(0.25).expect("a number"), INFINITY);
        // Given ends on both sides of 0 or many powers of two apart.
        for (x, low, high) in [
            (-5.0, -1e300, 2.0),
            (5.0, -2.0, 1e300),
            (3.0, 1.0, 1e300),
            (-3.0, -1e300, -1.0),
            (0.0, -1e300, 2.0),
            (0.0, -1e300, 0.0),
        ] {
            let step = Step::within(x, (Some(low), Some(high)));
            assert_eq!(step.ppf(0.25).expect("a number"), x);
            let calls = step.calls.get();
            assert!(calls < 80, "{x} in [{low:e}, {high:e}]: {calls}");
        }
    }

    /// Where the digits are easily lost: far tails, large shapes, shapes next to 0 and the smallest numbers.
    /// Reference values: mpmath with 60 digits.
    #[test]
    fn hard_arguments() {
        let t = |x: f64, df: f64| {
            let d = StudentT::new(df, 0.0, 1.0).expect("a distribution");
            d.pdf(x)
        };
        assert!(t(NAN, 1.0).is_nan());
        close(t(33.87, 23638.3), 2.1888780386416793e-244);
        close(t(33.86, 109579.9), 8.566451331817484e-249);
        close(t(9.12e69, 3.11), 1.1055678653458931e-287);
        close(t(8.47e32, 7.39), 9.231740949144346e-274);
        let beta = |a: f64, b: f64| Beta::new(a, b, 0.0, 1.0).expect("a distribution");
        for (a, b, x, sf) in [
            (
                0.0010239875114426361,
                0.0020968537417924145,
                0.3272535905048575,
                0.3286068426181938,
            ),
            (
                6235.665993979574,
                1.520285251530576e8,
                4.1019463335768076e-05,
                0.4946874025870285,
            ),
            (
                2697348493.1719613,
                4.437520767840642e9,
                0.3780535407060219,
                0.36538897638355977,
            ),
            (
                9.11425308299056e9,
                7.69058700566331e9,
                0.542365156209958,
                0.04935491421208341,
            ),
            (
                2.738619126554593e9,
                2077457292.5096722,
                0.5686399691175246,
                0.5644889184984158,
            ),
            (
                2134613211.4903376,
                4.073166197743306e9,
                0.34385403785255564,
                0.8757911998844627,
            ),
            (
                0.0010244356684419773,
                140626577.25765774,
                1e-300,
                0.4973416482544628,
            ),
            // One shape alone may be as large as it will.
            (
                6.0,
                1.72450561400943e54,
                6.261353946727605e-54,
                0.04231165730839324,
            ),
            (0.5, 1e290, 7e-291, 0.23672357063785734),
        ] {
            close(ContinuousCDF::sf(&beta(a, b), x), sf);
        }
        close(beta(30.0, 1e300).cdf(2.1e-299), 0.03741879727923305);
        let near = |got: f64, want: f64, error: f64| {
            assert!((got / want - 1.0).abs() <= error, "{got:e} {want:e}");
        };
        // The error grows with the logarithm of the density.
        for (a, b, x, pdf) in [
            (0.5, 1e250, 7e-251, 3.3486511469016698e+249),
            (1.0, 1e300, 7e-301, 4.9658530379140954e+299),
            (30.0, 1e300, 2.1e-299, 1.8951195295016782e+298),
            (1e9, 1e12, 0.000997854811921, 5.629661163193634e-280),
            (1e9, 1e12, 0.00100015192239, 6.604905815937136e-282),
            (2.5e9, 3e12, 0.000832035222574, 1.28463792482586e-279),
        ] {
            near(ContinuousDistribution::pdf(&beta(a, b), x), pdf, 2e-13);
        }
        // Here it is that of p, or of its logarithm, over the smaller shape.
        for (a, b, p, x, error) in [
            (
                0.0010106988863071674,
                8.147862313701645e-3,
                0.8846870016951766,
                0.0039033794518193005,
                1e-12,
            ),
            (
                0.0012839765266482322,
                30518150.529035747,
                0.6114406351862028,
                7.437770849297394e-175,
                1e-12,
            ),
            (1.0, 1e17, 0.5, 6.931471805599453e-18, 1e-14),
            (1.0, 1e306, 0.5, 6.931471805599453e-307, 1e-14),
            (30.0, 1e18, 0.5, 2.966733313822123e-17, 1e-14),
            (0.5, 1e17, 0.5, 2.274682115597864e-18, 1e-14),
        ] {
            near(beta(a, b).ppf(p).expect("a quantile"), x, error);
        }
        let q = 0.39611454570451377;
        let x = beta(0.0012311490249506723, 9.13627239547806).isf(q);
        near(x.expect("a quantile"), 7.827963205965476e-180, 1e-12);
        for (a, b, p, x) in [
            (0.5, 0.5, 3.75e-129, 3.469782797257977e-257),
            (0.75, 3.0, 5.75e-189, 3.1947444949192916e-252),
        ] {
            close(beta(a, b).ppf(p).expect("a quantile"), x);
        }
        // Quantiles that are no normal numbers any more.
        for (a, b, p, x) in [
            (7.1e-4, 2.0, 0.6, 1.2671615633e-313),
            (7e-4, 3.0, 0.6, 2.642184e-318),
            (1.4e-3, 2.0, 0.36, 4.357367e-318),
            (1e-4, 2.0, 0.3, 0.0),
            (1e-12, 2.0, 0.3, 0.0),
        ] {
            assert_eq!(beta(a, b).ppf(p).expect("a quantile"), x);
        }
        let x = beta(7.1e-4, 2.0).isf(0.4).expect("a quantile");
        assert_eq!(x, 1.2671615633e-313);
        assert_eq!(beta(1e17, 1.0).ppf(0.5).expect("a quantile"), 1.0);
        let x = beta(4.36214575867638e-7, 1.0).ppf(0.9996855128788772);
        near(x.expect("a quantile"), 7.0456175947e-314, 2e-8);
        assert_eq!(beta(1.0, 4e-7).isf(0.9997).expect("a quantile"), 1.0);
    }

    #[test]
    fn parameters_are_refused_as_before() {
        for (a, b, scale) in [
            (0.0, 1.0, 1.0),
            (1.0, 0.0, 1.0),
            (1.0, 1.0, 0.0),
            (-1.0, 1.0, 1.0),
            (1.0, -1.0, 1.0),
            (1.0, 1.0, -1.0),
        ] {
            let text =
                |e: Option<scirs2_stats::error::StatsError>| e.expect("an error").to_string();
            assert_eq!(
                text(Beta::new(a, b, 0.0, scale).err()),
                text(release::Beta::new(a, b, 0.0, scale).err())
            );
            assert_eq!(
                text(F::new(a, b, 0.0, scale).err()),
                text(release::F::new(a, b, 0.0, scale).err())
            );
            if b > 0.0 {
                assert_eq!(
                    text(ChiSquare::new(a, 0.0, scale).err()),
                    text(release::ChiSquare::new(a, 0.0, scale).err())
                );
                assert_eq!(
                    text(Gamma::new(a, scale, 0.0).err()),
                    text(release::Gamma::new(a, scale, 0.0).err())
                );
            }
        }
        assert!(MultivariateNormal::new(array![0.0], Array2::zeros((2, 2))).is_err());
        assert!(MultivariateNormal::new(array![0.0, 0.0], Array2::zeros((2, 1))).is_err());
        assert!(MultivariateNormal::new(array![0.0], Array2::zeros((1, 1))).is_err());
        let d = MultivariateNormal::new(array![0.0], Array2::ones((1, 1))).expect("a distribution");
        same(d.logpdf(&array![0.0, 0.0]), -INFINITY);
        same(d.pdf(&array![0.0, 0.0]), 0.0);
    }

    /// Ordinary numbers, for which the release's quantiles of the gamma distribution are right.
    #[test]
    fn right_quantiles_stay() {
        for a in [0.1, 1.0, 2.5, 100.0] {
            let d = Gamma::new(a, 1.0, 0.0).expect("a distribution");
            let r = release::Gamma::new(a, 1.0, 0.0).expect("a distribution");
            for p in [1e-280, 1e-10, 0.1, 0.5, 0.9] {
                assert_eq!(d.ppf(p).expect("a quantile"), r.ppf(p).expect("a quantile"));
                assert_eq!(d.isf(p).expect("a quantile"), r.isf(p).expect("a quantile"));
            }
        }
    }
}
