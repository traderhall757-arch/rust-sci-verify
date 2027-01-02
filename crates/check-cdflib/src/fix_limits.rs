//! `cdflib_fix` where the datasets do not look: arguments outside the range, the ends, other scales than 1, and
//! parameters of every size, mostly against the release, which is right there but for the last digits.

use cdflib::traits::{Continuous, ContinuousCdf, Discrete, DiscreteCdf};

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;
const P: [f64; 9] = [-0.1, 0.0, 1e-3, 0.3, 0.5, 0.8, 1.0, 1.1, NAN];

/// A value, or the text of an error.
type Value = Result<f64, String>;

/// Whether the values that the two crates give for `x` are the same but for 1e-11, and the quantiles, which come after
/// the tails, but for the tolerance of the release's search.
#[track_caller]
fn same<T>(x: &[T], [fix, release]: [Vec<Value>; 2], search: f64) {
    let quantiles = 2 * x.len()..2 * (x.len() + P.len());
    assert_eq!(fix.len(), release.len());
    for (i, (a, b)) in fix.iter().zip(&release).enumerate() {
        // Relative, and absolute below the second number.
        let (tolerance, small) = if quantiles.contains(&i) {
            (search, 0.1)
        } else {
            (1e-11, 1e-3)
        };
        let equal = match (a, b) {
            (Ok(a), Ok(b)) => {
                a.to_bits() == b.to_bits()
                    || a == b
                    || (a.is_nan() && b.is_nan())
                    || (a - b).abs() <= tolerance * b.abs().max(small)
            }
            (a, b) => a == b,
        };
        assert!(equal, "value {i} of {}: {a:?}, not {b:?}", release.len());
    }
}

fn close(value: f64, expected: f64, tolerance: f64) {
    assert!(
        value == expected || (value - expected).abs() <= tolerance * expected.abs(),
        "{value:e}, not {expected:e}"
    );
}

macro_rules! tables {
    ($name:ident, $krate:ident) => {
        mod $name {
            use super::*;
            use $krate::{Beta, Binomial, ChiSquared, FisherSnedecor, Gamma, Normal, StudentsT};

            /// Both tails at every argument and both quantiles at every probability.
            fn tails<D: ContinuousCdf>(d: &D, upper: impl Fn(f64) -> Value, x: &[f64]) -> Vec<Value>
            where
                D::Error: std::fmt::Display,
            {
                let mut all: Vec<Value> = x
                    .iter()
                    .flat_map(|&x| [d.cdf(x), d.ccdf(x)])
                    .map(Ok)
                    .collect();
                for p in P {
                    all.push(d.inverse_cdf(p).map_err(|e| e.to_string()));
                    all.push(upper(p));
                }
                all
            }
            fn densities<D: Continuous>(d: &D, x: &[f64]) -> Vec<Value> {
                x.iter()
                    .flat_map(|&x| [d.pdf(x), d.ln_pdf(x)])
                    .map(Ok)
                    .collect()
            }
            macro_rules! upper {
                ($d:expr) => {
                    |q| $d.inverse_ccdf(q).map_err(|e| e.to_string())
                };
            }

            pub(super) fn normal(mean: f64, sd: f64, x: &[f64]) -> Vec<Value> {
                let d = Normal::new(mean, sd);
                tails(&d, upper!(d), x)
            }
            pub(super) fn students_t(df: f64, x: &[f64]) -> Vec<Value> {
                let d = StudentsT::new(df);
                tails(&d, upper!(d), x)
            }
            pub(super) fn f(dfn: f64, dfd: f64, x: &[f64]) -> Vec<Value> {
                let d = FisherSnedecor::new(dfn, dfd);
                tails(&d, upper!(d), x)
            }
            pub(super) fn chi_squared(df: f64, x: &[f64]) -> Vec<Value> {
                let d = ChiSquared::new(df);
                let mut all = tails(&d, upper!(d), x);
                all.extend(densities(&d, x));
                all
            }
            pub(super) fn gamma(shape: f64, rate: f64, x: &[f64]) -> Vec<Value> {
                let d = Gamma::new(shape, rate);
                let mut all = tails(&d, upper!(d), x);
                all.extend(densities(&d, x));
                all
            }
            pub(super) fn beta(a: f64, b: f64, x: &[f64]) -> Vec<Value> {
                let d = Beta::new(a, b);
                let mut all = tails(&d, upper!(d), x);
                all.extend(densities(&d, x));
                all
            }
            pub(super) fn binomial(n: u64, pr: f64, s: &[u64]) -> Vec<Value> {
                let d = Binomial::new(n, pr);
                let values = |&s: &u64| [d.cdf(s), d.ccdf(s), d.pmf(s), d.ln_pmf(s)];
                s.iter().flat_map(values).map(Ok).collect()
            }
        }
    };
}
tables!(fix, cdflib_fix);
tables!(release, cdflib);

const X: [f64; 14] = [
    -INF, -3.0, -0.2, 0.0, 5e-324, 1e-300, 1e-8, 0.3, 1.0, 2.5, 17.0, 1e300, INF, NAN,
];

#[test]
fn ordinary_parameters_give_what_the_release_gives() {
    for (mean, sd) in [(0.0, 1.0), (2.0, 3.0), (-1e300, 1e299)] {
        same(
            &X,
            [fix::normal(mean, sd, &X), release::normal(mean, sd, &X)],
            1e-13,
        );
    }
    for df in [0.3, 1.0, 4.0, 77.0, 1e5] {
        let x = [
            -INF, -3.0, -0.2, 0.0, 1e-8, 0.3, 1.0, 2.5, 17.0, 1e100, INF, NAN,
        ];
        same(
            &x,
            [fix::students_t(df, &x), release::students_t(df, &x)],
            6e-8,
        );
    }
    for df in [0.3, 1.0, 2.0, 5.0, 77.0] {
        same(
            &X,
            [fix::chi_squared(df, &X), release::chi_squared(df, &X)],
            6e-8,
        );
        same(&X, [fix::f(df, 6.0, &X), release::f(df, 6.0, &X)], 6e-8);
        same(&X, [fix::f(6.0, df, &X), release::f(6.0, df, &X)], 6e-8);
        for rate in [1.0, 0.25, 30.0] {
            same(
                &X,
                [fix::gamma(df, rate, &X), release::gamma(df, rate, &X)],
                1e-11,
            );
        }
        for b in [0.4, 1.0, 3.0] {
            let x = [
                -1.0,
                0.0,
                1e-300,
                1e-8,
                0.3,
                0.5,
                0.9,
                1.0 - 1e-15,
                1.0,
                1.5,
                NAN,
            ];
            same(&x, [fix::beta(df, b, &x), release::beta(df, b, &x)], 6e-8);
            same(&x, [fix::beta(b, df, &x), release::beta(b, df, &x)], 6e-8);
        }
    }
    for n in [1, 4, 30] {
        for pr in [0.0, 1e-300, 0.1, 0.5, 0.97, 1.0] {
            let s: Vec<u64> = (0..n + 3).collect();
            same(
                &s,
                [fix::binomial(n, pr, &s), release::binomial(n, pr, &s)],
                1e-12,
            );
        }
    }
}

/// The number of a result.
#[track_caller]
fn number(r: Result<f64, impl std::fmt::Debug>) -> f64 {
    r.expect("a number")
}

#[test]
fn quantiles_at_huge_and_tiny_parameters() {
    use cdflib_fix::{Beta, ChiSquared, FisherSnedecor, Gamma};
    // The median of a chi-squared variable with 3 degrees of freedom, and ln 2.
    let (chi2, ln2) = (2.365_973_884_375_338, std::f64::consts::LN_2);
    close(number(ChiSquared::new(3.0).inverse_cdf(0.5)), chi2, 1e-13);
    for huge in [1e99, 1e101, 1e305] {
        close(
            number(FisherSnedecor::new(3.0, huge).inverse_ccdf(0.5)),
            chi2 / 3.0,
            1e-12,
        );
        close(
            number(FisherSnedecor::new(huge, 3.0).inverse_ccdf(0.5)),
            3.0 / chi2,
            1e-12,
        );
        close(
            number(Beta::new(1.0, huge).inverse_cdf(0.5)),
            ln2 / huge,
            1e-12,
        );
        close(number(Beta::new(huge, 1.0).inverse_cdf(0.5)), 1.0, 0.0);
        close(number(Gamma::new(huge, 1.0).inverse_cdf(0.1)), huge, 1e-15);
    }
}

#[test]
fn the_real_quantile_of_a_count() {
    use cdflib_fix::{Beta, Binomial};
    for (n, pr) in [
        (1_u32, 0.3),
        (1, 0.743_101_369_411_148_7),
        (12, 0.5),
        (1000, 0.02),
        (1_000_000, 0.9),
    ] {
        let d = Binomial::new(n.into(), pr);
        let count = f64::from(n);
        for q in [1e-250, 1e-20, 0.01, 0.2, 0.549_340_950_421_205_9] {
            // P(S > s) = I_pr(s + 1, n - s), also between the whole numbers.
            if q > d.ccdf(0) {
                assert!(d.inverse_ccdf(q).is_err());
                continue;
            }
            let s = number(d.inverse_ccdf(q));
            if s < count - 1e-3 {
                close(Beta::new(s + 1.0, count - s).cdf(pr), q, 1e-9);
            }
        }
        for p in [0.0, 0.3, 0.99, 1.0] {
            let release = cdflib::Binomial::new(n.into(), pr).inverse_cdf(p);
            assert_eq!(d.inverse_cdf(p), release);
        }
    }
}

#[test]
fn tiny_shapes_and_probabilities_outside_the_range() {
    for q in [-0.1, 1.1, NAN] {
        let fix = cdflib_fix::Binomial::new(9, 0.4).inverse_ccdf(q);
        let release = cdflib::Binomial::new(9, 0.4).inverse_ccdf(q);
        assert_eq!(
            fix.map_err(|e| e.to_string()),
            release.map_err(|e| e.to_string())
        );
        assert!(cdflib_fix::Binomial::new(9, 0.4).inverse_ccdf(q).is_err());
    }
    // For a tiny shape a the density is a x^(a - 1) e^-x, from the release's formula below 1e-290.
    for a in [1e-20, 1e-200, 1e-300, 1e-310] {
        for x in [1e-8, 0.3, 2.0] {
            let density = a * f64::exp(-x) / x;
            let tolerance = if a < 1e-307 { 1e-9 } else { 2e-13 };
            close(cdflib_fix::Gamma::new(a, 1.0).pdf(x), density, tolerance);
            close(
                cdflib_fix::ChiSquared::new(2.0 * a).pdf(2.0 * x),
                density / 2.0,
                tolerance,
            );
        }
    }
    // Half of a subnormal number of degrees of freedom is not exact.
    let (fix, release) = (
        cdflib_fix::ChiSquared::new(1.5e-323),
        cdflib::ChiSquared::new(1.5e-323),
    );
    assert_eq!(fix.ln_pdf(1.0).to_bits(), release.ln_pdf(1.0).to_bits());
    let d = cdflib_fix::Beta::new(1e-20, 3.0);
    close(d.pdf(0.25), 1e-20 * 0.75 * 0.75 / 0.25, 1e-13);
}

#[test]
fn standard_scores_that_overflow() {
    for (mean, sd) in [
        (-1.445_206_629_495_809e308, 1.439_693_445_829_429_4e307),
        (1.5e308, 2e307),
        (-7.855, 0.25),
    ] {
        let x = [-1.75e308, -2e307, 4.843e307, 1.5e308, 1.75e308];
        let release = release::normal(mean, sd, &x);
        same(&x, [fix::normal(mean, sd, &x), release], 1e-13);
    }
    let (fix, release) = (
        cdflib_fix::Normal::new(-1.445_206_629_495_809e308, 1.439_693_445_829_429_4e307),
        cdflib::Normal::new(-1.445_206_629_495_809e308, 1.439_693_445_829_429_4e307),
    );
    close(fix.ccdf(4.843e307), release.ccdf(4.843e307), 1e-12);
}

#[test]
fn a_parameter_below_1_beside_a_large_one() {
    // The expected values are from mpmath with 400 digits.
    use cdflib_fix::{Beta, FisherSnedecor, Gamma, StudentsT};
    close(Beta::new(2e-3, 5e3).ccdf(1e-9), 0.02299275383136982, 5e-13);
    close(
        Beta::new(5e3, 2e-3).cdf(0.999_999_9),
        0.013953591008075132,
        5e-13,
    );
    close(
        number(StudentsT::new(0.05).inverse_ccdf(0.3)),
        3119.2191460329313,
        1e-12,
    );
    let f = FisherSnedecor::new(3.841_653_899_310_074e20, 1.176_154_489_072_867_4e-11);
    close(
        number(f.inverse_cdf(1.176_034_205_911_216_3e-9)),
        7.415_312_955_992_662e75,
        1e-12,
    );
    let gamma = Gamma::new(1.435_647_194_588_546_2e-254, 1.0);
    close(
        number(gamma.inverse_ccdf(2.593_136_090_802_036_6e-254)),
        0.101_861_713_218_335_06,
        1e-12,
    );
    // A quantile next to the shape.
    let gamma = Gamma::new(4_782_643.513_280_578, 1.0);
    let q = 0.499_937_538_375_651_36;
    close(gamma.ccdf(number(gamma.inverse_ccdf(q))), q, 1e-12);
}

#[test]
fn parameters_so_large_that_the_distributions_are_normal() {
    use cdflib_fix::{Beta, FisherSnedecor, Gamma, StudentsT};
    // The normal deviates of 1e-100 and 5e-52.
    let (z, t) = (-21.273_453_560_965_326, 15.131_750_228_659_284);
    let score = |x: f64, mean: f64, sd: f64| (x - mean) / sd;
    let x = number(Gamma::new(1.1e20, 1.0).inverse_cdf(1e-100));
    close(score(x, 1.1e20, 1.1e20_f64.sqrt()), z, 1e-5);
    let f = number(FisherSnedecor::new(4e20, 9e20).inverse_cdf(1e-100));
    close(f.ln(), z * (2.0 / 4e20 + 2.0 / 9e20_f64).sqrt(), 1e-5);
    close(number(StudentsT::new(1e190).inverse_ccdf(5e-52)), t, 1e-12);
    for huge in [1e101, 1e305] {
        let chi2 = number(cdflib_fix::ChiSquared::new(0.3).inverse_ccdf(1e-50));
        close(
            number(FisherSnedecor::new(0.3, huge).inverse_ccdf(1e-50)),
            chi2 / 0.3,
            1e-12,
        );
    }
    let d = Beta::new(2.391_589_877_884_159_3e20, 3.272_131_004_384_462_5e21);
    close(
        d.cdf(0.068_111_431_499_378_66),
        0.209_225_555_757_754_12,
        1e-9,
    );
    let d = Beta::new(3.311_668_613_853_586_4e21, 3.794_984_976_558_056e20);
    close(
        d.cdf(0.897_187_397_274_407_7),
        2.549_197_757_122_598e-21,
        5e-8,
    );
    assert_eq!(Beta::new(1e160, 2.9e160).cdf(0.25), 0.0);
    // The sum of the parameters is no double: CDFLIB's value.
    let (fix, release) = (
        Beta::new(1.2e308, 1.2e308),
        cdflib::Beta::new(1.2e308, 1.2e308),
    );
    assert_eq!(fix.cdf(0.5).to_bits(), release.cdf(0.5).to_bits());
}

#[test]
fn binomial_masses_at_the_ends_are_exact() {
    let n = 1883;
    assert_eq!(cdflib_fix::Binomial::new(n, 0.0).ln_pmf(0), 0.0);
    assert_eq!(cdflib_fix::Binomial::new(n, 1.0).ln_pmf(n), 0.0);
}
