//! The discrete distributions of part 127 (patch sections 13 and 14) off the reference grid: large counts,
//! extreme parameters, weights of all sizes, the ends of the quantiles and `try_inverse_cdf`.
//!
//! The tables hold true values: closed forms and exact fractions, evaluated with mpmath at 420 bits
//! and more. Each starts with chosen points, one or more for every branch, and goes on with random ones.

use std::f64::consts::{LN_2, LN_10};

use nalgebra::Vector2;
use statrs::distribution::{Continuous as _, Discrete as _};
use statrs::statistics::{Max, Min};
use statrs_fix::distribution::{
    Categorical, Chi, ContinuousCDF as _, DiscreteCDF, DiscreteUniform, Empirical, FisherSnedecor,
    Geometric, Hypergeometric, InverseCdfError, Multinomial, NegativeBinomial, Poisson,
};
use statrs_fix::function::factorial;

use crate::watchdog::Watchdog;

/// Asserts that each value is within its relative error of the true one, which counts as the
/// smallest normal number where it is below that; infinities and zeros must be equal.
fn assert_near<const N: usize>(label: &str, got: [f64; N], want: [f64; N], errors: [f64; N]) {
    for ((got, want), error) in got.into_iter().zip(want).zip(errors) {
        assert!(
            got.to_bits() == want.to_bits()
                || (got - want).abs() <= error * want.abs().max(f64::MIN_POSITIVE),
            "{label}: {got:e}, not {want:e}"
        );
    }
}

/// The errors allowed for a pmf and its logarithm; the largest found on 750,000 random points are
/// 1.2e-13 and 5.1e-15.
const DENSITY: [f64; 2] = [1.5e-13, 1e-14];

#[test]
fn probabilities_beyond_the_grid() {
    let dog = Watchdog::start("probabilities_beyond_the_grid");
    for &(rate, x, want) in POISSON {
        let d = Poisson::new(rate).expect("valid parameters");
        let got = dog.time(|| [d.pmf(x), d.ln_pmf(x)]);
        assert_near(&format!("Poisson({rate}) at {x}"), got, want, DENSITY);
    }
    for &(p, x, want) in GEOMETRIC {
        let d = Geometric::new(p).expect("valid parameters");
        let got = dog.time(|| [d.pmf(x), d.ln_pmf(x)]);
        // The first 64 are nearest or next to it.
        let errors = if x <= 64 {
            [2.3e-16, 1e-15]
        } else {
            [1.5e-13, 1e-15]
        };
        assert_near(&format!("Geometric({p}) at {x}"), got, want, errors);
    }
    for &(r, p, x, want) in NEGATIVE_BINOMIAL {
        let d = NegativeBinomial::new(r, p).expect("valid parameters");
        let got = dog.time(|| [d.pmf(x), d.ln_pmf(x)]);
        assert_near(
            &format!("NegativeBinomial({r}, {p}) at {x}"),
            got,
            want,
            DENSITY,
        );
    }
    for &([population, successes, draws, x], want) in HYPERGEOMETRIC {
        let d = Hypergeometric::new(population, successes, draws).expect("valid parameters");
        let got = dog.time(|| [d.pmf(x), d.ln_pmf(x), d.cdf(x), d.sf(x)]);
        // Exact binomial coefficients up to a population of 56.
        let error = if population <= 56 { 1e-15 } else { 1.5e-13 };
        assert_near(
            &format!("Hypergeometric({population}, {successes}, {draws}) at {x}"),
            got,
            want,
            [error, 1e-14, error, error],
        );
    }
    for &([population, successes, draws, x], want) in HYPERGEOMETRIC_PMF {
        let d = Hypergeometric::new(population, successes, draws).expect("valid parameters");
        let got = dog.time(|| [d.pmf(x), d.ln_pmf(x)]);
        let label = format!("Hypergeometric({population}, {successes}, {draws}) at {x}");
        assert_near(&label, got, want, DENSITY);
    }
    for &([min, max, x], want) in UNIFORM {
        let d = DiscreteUniform::new(min, max).expect("valid parameters");
        let got = dog.time(|| [d.pmf(x), d.ln_pmf(x), d.cdf(x), d.sf(x)]);
        assert_near(
            &format!("DiscreteUniform({min}, {max}) at {x}"),
            got,
            want,
            [5e-16; 4],
        );
    }
    for &(weights, x, want) in CATEGORICAL {
        let d = Categorical::new(weights).expect("valid parameters");
        let got = dog.time(|| [d.pmf(x), d.ln_pmf(x), d.cdf(x), d.sf(x)]);
        assert_near(
            &format!("Categorical({weights:?}) at {x}"),
            got,
            want,
            [5e-16; 4],
        );
    }
    for &(weights, n, x, want) in MULTINOMIAL {
        let d = Multinomial::new(weights.to_vec(), n).expect("valid parameters");
        let counts = x.to_vec().into();
        let got = dog.time(|| [d.pmf(&counts), d.ln_pmf(&counts)]);
        assert_near(
            &format!("Multinomial({weights:?}, {n}) at {x:?}"),
            got,
            want,
            DENSITY,
        );
    }
}

#[test]
fn quantiles_beyond_the_grid() {
    let dog = Watchdog::start("quantiles_beyond_the_grid");
    for &(p, level, want) in GEOMETRIC_QUANTILES {
        let d = Geometric::new(p).expect("valid parameters");
        let got = dog.time(|| (d.inverse_cdf(level), d.try_inverse_cdf(level)));
        assert_eq!(got, (want, Ok(want)), "Geometric({p}) at {level}");
    }
    for &([population, successes, draws], level, want) in HYPERGEOMETRIC_QUANTILES {
        let d = Hypergeometric::new(population, successes, draws).expect("valid parameters");
        let got = dog.time(|| (d.inverse_cdf(level), d.try_inverse_cdf(level)));
        let label = format!("Hypergeometric({population}, {successes}, {draws}) at {level}");
        assert_eq!(got, (want, Ok(want)), "{label}");
    }
    for &(min, max, level, want) in UNIFORM_QUANTILES {
        let d = DiscreteUniform::new(min, max).expect("valid parameters");
        let got = dog.time(|| (d.inverse_cdf(level), d.try_inverse_cdf(level)));
        assert_eq!(
            got,
            (want, Ok(want)),
            "DiscreteUniform({min}, {max}) at {level}"
        );
    }
    for &(weights, level, want) in CATEGORICAL_QUANTILES {
        let d = Categorical::new(weights).expect("valid parameters");
        let got = dog.time(|| (d.inverse_cdf(level), d.try_inverse_cdf(level)));
        assert_eq!(got, (want, Ok(want)), "Categorical({weights:?}) at {level}");
    }
    for &(sample, level, want) in EMPIRICAL_QUANTILES {
        let d: Empirical = sample.iter().copied().collect();
        let got = dog.time(|| d.inverse_cdf(level));
        assert_eq!(
            got.to_bits(),
            want.to_bits(),
            "Empirical({sample:?}) at {level}"
        );
    }
}

/// `try_inverse_cdf` where `inverse_cdf` saturates or panics (findings 068 and 069).
#[test]
fn quantiles_that_no_count_holds() {
    use InverseCdfError::{ArgumentOutOfRange, QuantileOutOfRange};

    fn check<D: DiscreteCDF<u64, f64>>(label: &str, d: &D, at_one: Result<u64, InverseCdfError>) {
        for level in [-1e-300, 1.0 + f64::EPSILON, f64::NAN, f64::INFINITY] {
            assert_eq!(
                d.try_inverse_cdf(level),
                Err(ArgumentOutOfRange),
                "{label} at {level}"
            );
        }
        assert_eq!(d.try_inverse_cdf(1.0), at_one, "{label} at 1");
        assert_eq!(d.try_inverse_cdf(0.0), Ok(d.min()), "{label} at 0");
        assert_eq!(
            d.try_inverse_cdf(0.4),
            Ok(d.inverse_cdf(0.4)),
            "{label} at 0.4"
        );
        assert_eq!(
            d.try_inverse_cdf(0.9),
            Ok(d.inverse_cdf(0.9)),
            "{label} at 0.9"
        );
    }
    let none = Err(QuantileOutOfRange);
    check("Poisson(4.5)", &Poisson::new(4.5).expect("valid"), none);
    let negative_binomial = |r, p| NegativeBinomial::new(r, p).expect("valid");
    check(
        "NegativeBinomial(2, 0.3)",
        &negative_binomial(2.0, 0.3),
        none,
    );
    // Never a failure: the support is the 0 alone.
    check(
        "NegativeBinomial(2, 1)",
        &negative_binomial(2.0, 1.0),
        Ok(0),
    );
    // No success needed: never a failure either (statrs's `inverse_cdf` panics, like its cdf).
    for level in [0.0, 0.4, 0.9, 1.0] {
        assert_eq!(negative_binomial(0.0, 0.3).try_inverse_cdf(level), Ok(0));
    }
    assert_eq!(
        negative_binomial(0.0, 0.3).try_inverse_cdf(1.5),
        Err(ArgumentOutOfRange)
    );
    check("Geometric(0.3)", &Geometric::new(0.3).expect("valid"), none);
    check("Geometric(1)", &Geometric::new(1.0).expect("valid"), Ok(1));
    // The default method, for distributions with a largest value.
    let table = Hypergeometric::new(100, 40, 10).expect("valid");
    check("Hypergeometric(100, 40, 10)", &table, Ok(10));
    check(
        "Categorical",
        &Categorical::new(&[1.0, 2.0, 0.0]).expect("valid"),
        Ok(1),
    );

    // Quantiles above 2^64 before the level is 1.
    let rare = Geometric::new(1e-19).expect("valid");
    assert_eq!(rare.try_inverse_cdf(0.9), none);
    assert!(rare.try_inverse_cdf(0.5).is_ok());
    assert_eq!(
        Geometric::new(5e-324).expect("valid").try_inverse_cdf(0.9),
        none
    );
    assert_eq!(negative_binomial(1.0, 1e-19).try_inverse_cdf(0.9), none);
    assert_eq!(negative_binomial(1.0, 1e-20).try_inverse_cdf(0.4), none);
    assert!(negative_binomial(1.0, 1e-19).try_inverse_cdf(0.4).is_ok());
    assert_eq!(
        Poisson::new(1e30).expect("valid").try_inverse_cdf(0.4),
        none
    );
    // `inverse_cdf` keeps its answer there.
    assert_eq!(Poisson::new(4.5).expect("valid").inverse_cdf(1.0), u64::MAX);
    assert_eq!(negative_binomial(2.0, 0.3).inverse_cdf(1.0), u64::MAX);
    assert_eq!(rare.inverse_cdf(1.0), u64::MAX);
    assert_eq!(rare.inverse_cdf(0.0), 1);
    assert_eq!(Geometric::new(1.0).expect("valid").inverse_cdf(0.5), 1);
}

/// Whether `f` panics.
fn panics<T>(f: impl FnOnce() -> T + std::panic::UnwindSafe) -> bool {
    std::panic::catch_unwind(f).is_err()
}

/// What the constructors refuse, the ends of the supports, and the levels at which the quantiles
/// panic. Errors as in statrs, except for the infinite weights that it took (finding 077).
#[test]
fn constructors_ends_and_panics() {
    use statrs::distribution::{CategoricalError, GeometricError, MultinomialError, PoissonError};
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for p in [0.0, -0.1, 1.5, nan] {
        assert_eq!(Geometric::new(p), Err(GeometricError::ProbabilityInvalid));
    }
    assert_eq!(Poisson::new(0.0), Err(PoissonError::LambdaInvalid));
    let far = Poisson::new(inf).expect("statrs takes it");
    assert_eq!((far.pmf(3), far.ln_pmf(3), far.pmf(0)), (0.0, -inf, 0.0));
    assert_eq!((far.min(), far.max()), (0, u64::MAX));
    let sometimes = Geometric::new(0.3).expect("valid");
    let always = Geometric::new(1.0).expect("valid");
    assert_eq!(
        (sometimes.min(), sometimes.max(), always.max()),
        (1, u64::MAX, 1)
    );
    assert_eq!((sometimes.cdf(0), sometimes.sf(0)), (0.0, 1.0));
    for r in [0.0, inf] {
        let d = NegativeBinomial::new(r, 0.5).expect("valid");
        assert_eq!((d.pmf(2), d.ln_pmf(2)), (0.0, -inf));
    }
    let none = NegativeBinomial::new(0.0, 0.0).expect("valid");
    assert_eq!((none.pmf(0), none.ln_pmf(0)), (1.0, 0.0));
    let impossible = NegativeBinomial::new(2.0, 0.0).expect("valid");
    assert_eq!((impossible.pmf(0), impossible.ln_pmf(0)), (0.0, -inf));

    let whole = Hypergeometric::new(u64::MAX, u64::MAX, u64::MAX).expect("valid");
    assert_eq!((whole.min(), whole.max()), (u64::MAX, u64::MAX));
    let half = Hypergeometric::new(100, 60, 70).expect("valid");
    assert_eq!((half.min(), half.max()), (30, 60));

    for (weights, error) in [
        (&[][..], CategoricalError::ProbMassEmpty),
        (&[0.0, 0.0], CategoricalError::ProbMassSumZero),
        (&[1.0, -1.0], CategoricalError::ProbMassHasInvalidElements),
        (&[1.0, nan], CategoricalError::ProbMassHasInvalidElements),
        (&[1.0, inf], CategoricalError::ProbMassHasInvalidElements),
    ] {
        assert_eq!(Categorical::new(weights), Err(error), "{weights:?}");
    }
    let three = Categorical::new(&[1.0, 2.0, 3.0]).expect("valid");
    assert_eq!((three.min(), three.max()), (0, 2));

    for (weights, error) in [
        (vec![1.0], MultinomialError::NotEnoughProbabilities),
        (vec![0.0, 0.0], MultinomialError::ProbabilitySumZero),
        (vec![1.0, -1.0], MultinomialError::ProbabilityInvalid),
        (vec![1.0, nan], MultinomialError::ProbabilityInvalid),
        (vec![1.0, inf], MultinomialError::ProbabilityInvalid),
    ] {
        assert_eq!(
            Multinomial::new(weights.clone(), 3),
            Err(error),
            "{weights:?}"
        );
    }
    let fixed = Multinomial::new_from_nalgebra(Vector2::new(0.3, 0.7), 1000).expect("valid");
    let free = Multinomial::new(vec![0.3, 0.7], 1000).expect("valid");
    let counts = vec![314, 686].into();
    assert_eq!(
        fixed.pmf(&Vector2::new(314, 686)).to_bits(),
        free.pmf(&counts).to_bits()
    );
    assert!(
        panics(|| free.pmf(&vec![1, 2, 997].into())),
        "three counts for two weights"
    );

    let sample: Empirical = [3.0, 1.0].into_iter().collect();
    for level in [-0.1, 1.1, nan] {
        assert!(
            panics(|| three.inverse_cdf(level)),
            "Categorical at {level}"
        );
        assert!(panics(|| sample.inverse_cdf(level)), "Empirical at {level}");
        assert!(
            panics(|| sometimes.inverse_cdf(level)),
            "Geometric at {level}"
        );
    }
}

/// Where one more term, one more digit or the other tail decides the result.
#[test]
fn details_of_the_sums() {
    let dog = Watchdog::start("details_of_the_sums");
    let table = |population, successes, draws| {
        Hypergeometric::new(population, successes, draws).expect("valid parameters")
    };
    // A probability next to 1 with no success left: the logarithm needs the smallest count first.
    let got = table(1_000_000_000, 5, 999_999_998).ln_pmf(5);
    assert_near("ln_pmf next to 1", [got], [-1.000000003e-08], [1e-15]);
    // Probabilities below a mode of 1: 1 minus the rest would lose half of their digits.
    for (successes, draws) in [(1, 999_999), (999_999, 1)] {
        let got = table(1_000_000, successes, draws).cdf(0);
        assert_near("a small cdf below the mode", [got], [1e-6], [1e-14]);
    }
    // The nearest double, which the sum has only with its rounding errors put back.
    let got = table(46, 16, 22).cdf(7);
    assert_near("a compensated sum", [got], [0.46310234447207715], [2e-16]);
    // A standard deviation of 4e5: the sum must not stop early.
    let got = dog.time(|| {
        table(4_000_000_000_000, 2_000_000_000_000, 1_000_000_000_000).cdf(499_999_500_000)
    });
    assert_near("a wide distribution", [got], [0.12410677600526346], [3e-13]);
    // 2e10 values below x, of which the sum needs a millionth.
    let long = table(
        4_000_000_000_000_000_000,
        2_000_000_000_000_000_000,
        40_000_000_000,
    );
    let got = dog.time(|| long.cdf(19_999_800_000));
    assert_near("a long support", [got], [0.02275040136377295], [3e-13]);

    // Counts that no `f64` holds.
    for (r, p, x, want) in [
        (
            10_000_000_000_000_000_000.0,
            0.5,
            10000000006000000333,
            [3.626853311220639e-11, -24.040070607008083],
        ),
        (
            10_000_000_000_000_000_000.0,
            0.5,
            9999999991000000777,
            [1.1774674054986873e-11, -25.165070157514343],
        ),
    ] {
        let d = NegativeBinomial::new(r, p).expect("valid parameters");
        assert_near(
            &format!("NegativeBinomial({r}, {p}) at {x}"),
            [d.pmf(x), d.ln_pmf(x)],
            want,
            DENSITY,
        );
    }

    // The rounding of the count itself moves the density by 1e-13 here.
    let d = NegativeBinomial::new(2.5, 1e-19).expect("valid parameters");
    let got = [d.pmf(18_446_744_073_709_548_545)];
    assert_near("a rounded count", got, [2.9792810069614694e-20], [3e-14]);

    // Weights of any size: the same digits after a multiplication by a power of 2.
    for weights in [
        &[0.3, 7.1, 0.7, 11.3, 2.9, 0.1, 5.3, 1.7, 3.1][..],
        &[1.5, 8.8, 5.2, 1.3],
        &[2.0, 4.9, 2.2, 2.1],
        &[1.0, 1.4, 8.8],
    ] {
        let plain = Categorical::new(weights).expect("valid parameters");
        for scale in [2f64.powi(-1000), 2f64.powi(-900), 2f64.powi(1018)] {
            let scaled: Vec<f64> = weights.iter().map(|w| w * scale).collect();
            let scaled = Categorical::new(&scaled).expect("valid parameters");
            assert_eq!(scaled, plain, "{scale:e}");
        }
    }
}

/// Levels at which the two ways to a quantile, or two neighbouring counts, meet.
#[test]
fn quantiles_at_the_limits() {
    let none = Err(InverseCdfError::QuantileOutOfRange);
    // The cdf is exactly 3/4 at 0.
    let d = Categorical::new(&[3.0, 1.0]).expect("valid parameters");
    assert_eq!(d.inverse_cdf(0.75), 0);
    // The cdf at 0 is the double below 1/2, but the sf rounds to 1/2.
    let tiny = 2f64.powi(-54);
    let d = Categorical::new(&[0.5 - tiny, 0.5, tiny]).expect("valid parameters");
    assert_eq!((d.cdf(0), d.sf(0)), (0.5 - tiny, 0.5));
    assert_eq!(d.inverse_cdf(0.5), 1);

    // By symmetry the cdf of the count 2^64 - 1 is exactly 1/2, so it is the quantile.
    let d = NegativeBinomial::new(2f64.powi(64), 0.5).expect("valid parameters");
    assert_eq!(d.try_inverse_cdf(0.5), Ok(u64::MAX));
    // 1 - p is 1 here, as the sf is.
    let d = Poisson::new(1e25).expect("valid parameters");
    assert_eq!(d.try_inverse_cdf(1e-20), none);
    // The quantile is just above 2^64.
    let d = Geometric::new(2f64.powi(-124)).expect("valid parameters");
    assert_eq!(d.try_inverse_cdf(2f64.powi(-60)), none);

    /// A distribution that a third party could write: its largest value falls short of 1.
    struct Short;
    impl Min<u64> for Short {
        fn min(&self) -> u64 {
            0
        }
    }
    impl Max<u64> for Short {
        fn max(&self) -> u64 {
            3
        }
    }
    impl DiscreteCDF<u64, f64> for Short {
        fn cdf(&self, x: u64) -> f64 {
            [0.25, 0.5, 0.75, 0.875][x.min(3) as usize]
        }
    }
    assert_eq!(Short.try_inverse_cdf(0.6), Ok(2));
    assert_eq!(Short.try_inverse_cdf(0.875), Ok(3));
    assert_eq!(Short.try_inverse_cdf(0.9), none);
}

/// `Empirical`'s copies of statrs's methods, which part 13 leaves alone.
#[test]
fn empirical_samples_change_as_in_statrs() {
    use statrs::distribution::{ContinuousCDF as _, Empirical as UpEmpirical};
    let mut fix = Empirical::new().expect("never an error");
    let mut up = UpEmpirical::new().expect("never an error");
    // (value, added or removed); a NaN and a value that is not there change nothing.
    for (x, add) in [
        (2.0, true),
        (f64::NAN, true),
        (2.0, true),
        (-1.0, true),
        (7.0, false),
        (f64::NAN, false),
        (5.0, true),
        (2.0, false),
        (-1.0, false),
        (5.0, false),
        (2.0, false),
        (4.0, true),
    ] {
        if add {
            fix.add(x);
            up.add(x);
        } else {
            fix.remove(x);
            up.remove(x);
        }
        // All fields, the mean and the variance too.
        assert_eq!(format!("{fix:?}"), format!("{up:?}"));
        for at in [-2.0, -1.0, 2.0, 4.0, 6.0] {
            let same = |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
            assert!(
                same(fix.cdf(at), up.cdf(at)) && same(fix.sf(at), up.sf(at)),
                "at {at}"
            );
        }
    }
    assert_eq!(
        (fix.min(), fix.max(), fix.inverse_cdf(0.3)),
        (4.0, 4.0, 4.0)
    );
}

/// Section 14 of the patch. The largest errors found on 40,000 random inputs each are 5.3e-16
/// and 3.6e-15; coefficients below 2^53 are exact.
#[test]
fn coefficients_beyond_the_grid() {
    let dog = Watchdog::start("coefficients_beyond_the_grid");
    for &(n, k, want) in LN_BINOMIAL {
        let got = dog.time(|| factorial::ln_binomial(n, k));
        assert_near(&format!("ln_binomial({n}, {k})"), [got], [want], [1e-15]);
    }
    for (n, k) in [(0, 1), (3, 4), (1_000_000, u64::MAX)] {
        let got = factorial::ln_binomial(n, k);
        assert!(
            got.is_infinite() && got < 0.0,
            "ln_binomial({n}, {k}): {got}"
        );
    }
    for &(x, want) in MULTINOMIAL_COEFFICIENT {
        let n = x.iter().sum();
        let got = dog.time(|| factorial::checked_multinomial(n, x).expect("the sum of the counts"));
        let error = if want < 2f64.powi(53) { 0.0 } else { 5e-15 };
        assert_near(&format!("{x:?}"), [got], [want], [error]);
        assert_eq!(
            factorial::multinomial(n, x).to_bits(),
            got.to_bits(),
            "{x:?}"
        );
    }
    // Counts that do not add up to n, or to more than 2^64.
    for (n, x) in [
        (0, &[1][..]),
        (1, &[]),
        (4, &[2, 3]),
        (6, &[2, 3]),
        (0, &[1 << 63, 1 << 63]),
        (1, &[u64::MAX, 2]),
    ] {
        assert_eq!(factorial::checked_multinomial(n, x), None, "{n}, {x:?}");
        assert!(panics(|| factorial::multinomial(n, x)), "{n}, {x:?}");
    }
}

/// Section 14 of the patch: at the lower end of the support the densities of `Chi` and
/// `FisherSnedecor` have the value of their formulas (finding 289), where statrs answers 0.
#[test]
fn densities_at_zero() {
    let inf = f64::INFINITY;
    let half_normal = std::f64::consts::FRAC_2_SQRT_PI * std::f64::consts::FRAC_1_SQRT_2;
    for x in [0.0, -0.0] {
        for (k, want) in [(1, half_normal), (2, 0.0), (3, 0.0), (200, 0.0)] {
            let d = Chi::new(k).expect("valid parameters");
            let got = [d.pdf(x), d.ln_pdf(x)];
            assert_near(&format!("Chi({k})"), got, [want, want.ln()], [2.3e-16; 2]);
        }
        for d2 in [0.3, 2.0, 1e10] {
            for (d1, want) in [
                (1e-3, inf),
                (2.0_f64.next_down(), inf),
                (2.0, 1.0),
                (2.0_f64.next_up(), 0.0),
                (300.0, 0.0),
            ] {
                let d = FisherSnedecor::new(d1, d2).expect("valid parameters");
                let got = [d.pdf(x), d.ln_pdf(x)];
                assert_near(&format!("F({d1}, {d2})"), got, [want, want.ln()], [0.0; 2]);
            }
        }
    }
    for x in [-5e-324, -1.0, -inf, inf] {
        let (chi, f) = (Chi::new(1), FisherSnedecor::new(1.0, 2.0));
        let (chi, f) = (chi.expect("valid"), f.expect("valid"));
        let got = [chi.pdf(x), f.pdf(x), chi.ln_pdf(x), f.ln_pdf(x)];
        assert_near(
            &format!("beyond the ends, {x}"),
            got,
            [0.0, 0.0, -inf, -inf],
            [0.0; 4],
        );
    }
}

/// (rate, count, [pmf, ln pmf]).
const POISSON: &[(f64, u64, [f64; 2])] = &[
    (1e-300, 1, [1e-300, -690.7755278982137]),
    (1e-300, 0, [1.0, -1e-300]),
    (2.5, 0, [0.0820849986238988, -2.5]),
    (2.5, 1, [0.205212496559747, -1.583709268125845]),
    (2.5, 3, [0.21376301724973645, -1.5428872736055899]),
    (
        100000000000000.0,
        100_000_000_000_007,
        [3.9894228040132063e-8, -17.037034184163275],
    ),
    (
        1e19,
        10_000_000_003_000_000_000,
        [8.044101630717859e-11, -23.243496916753106],
    ),
    (3.5, 170, [1.2904906374081317e-216, -497.10335760157477]),
    (700.0, 0, [9.85967654375977e-305, -700.0]),
    (800.0, 0, [0.0, -800.0]),
    (1e300, 18_446_744_073_709_551_615, [0.0, -1e300]),
    (
        0.25,
        18_446_744_073_709_551_615,
        [0.0, -8.254496265096658e20],
    ),
    (
        4.628742318050416e17,
        462_874_258_276_442_752,
        [0.0, -778.195999677595],
    ),
    (
        123.3720516268147,
        6,
        [1.2887449680116675e-44, -101.06007523994623],
    ),
    (
        1789853891069370.2,
        1_789_852_314_233_333,
        [2.08887479805927e-310, -713.0647532812872],
    ),
    (
        9441142747.296448,
        9_442_433_599,
        [1.9502435193432462e-44, -100.64578984524495],
    ),
    (
        978.0007385196092,
        1609,
        [1.3937246006130093e-76, -174.66448733526266],
    ),
    (752.0376921564673, 0, [0.0, -752.0376921564673]),
    (445587.22010046546, 471_922, [0.0, -770.7674847871041]),
    (
        103550918.89346945,
        103_280_685,
        [2.106508282923719e-158, -363.06341295855134],
    ),
    (
        1.0288916375034565e19,
        10_288_916_460_737_169_408,
        [1.2024958625066312e-165, -379.7421410617686],
    ),
    (
        0.09198375410594063,
        11,
        [9.114202610265377e-20, -43.84186793662301],
    ),
    (
        45.19544493804057,
        214,
        [1.6909545342242824e-73, -167.5634186059268],
    ),
    (
        34182133859.057865,
        34_175_867_725,
        [7.681804226579214e-256, -587.4229293615709],
    ),
    (
        35608189723361.26,
        35_608_374_149_128,
        [2.5522995331032156e-215, -494.11880026321916],
    ),
    (
        1349803010.4039445,
        1_350_611_040,
        [1.0484045002237289e-110, -253.23709074441885],
    ),
];

/// (p, trials, [pmf, ln pmf]).
const GEOMETRIC: &[(f64, u64, [f64; 2])] = &[
    (0.3, 1, [0.3, -1.2039728043259361]),
    (0.3, 2, [0.21, -1.5606477482646683]),
    (0.3, 64, [5.2275449470107295e-11, -23.674494272466074]),
    (0.3, 65, [3.6592814629075104e-11, -24.03116921640481]),
    (0.3, 66, [2.5614970240352574e-11, -24.38784416034354]),
    (1e-17, 63, [9.999999999999995e-18, -39.14394658089878]),
    (
        1e-17,
        9_007_199_254_740_993,
        [9.138653914054056e-18, -39.234018573446185],
    ),
    (
        1e-19,
        18_446_744_073_709_551_615,
        [1.5807678114641745e-20, -45.593791174257824],
    ),
    (1.0, 1, [1.0, 0.0]),
    (1.0, 2, [0.0, f64::NEG_INFINITY]),
    (0.5, 0, [0.0, f64::NEG_INFINITY]),
    (
        0.9999999999999999,
        3,
        [1.2325951644078308e-32, -73.4736011393542],
    ),
    (
        1e-10,
        2_147_483_648,
        [8.067444200033007e-11, -23.240599294651194],
    ),
    (
        1e-10,
        2_147_483_653,
        [8.067444195999285e-11, -23.240599295151195],
    ),
    (0.9999, 70, [9.998999999924014e-277, -635.5135856713646]),
    (1e-300, 1_000_000_000_000_000, [1e-300, -690.7755278982137]),
    (
        1.9288929421718336e-19,
        18_518_932_662_743_256,
        [1.9220150278905056e-19, -43.095742637487696],
    ),
    (
        4.123216050242408e-19,
        634_428,
        [4.1232160502413295e-19, -42.33248331331227],
    ),
    (
        1.983301722907283e-19,
        1_057_972_072_379_689_344,
        [1.607910016557452e-19, -43.27418155754823],
    ),
    (
        0.002200858848737051,
        1182,
        [0.00016312620957803468, -8.720986364877048],
    ),
    (
        6.105330372951615e-19,
        5_389_542_766_401_605_632,
        [2.2733474649754306e-20, -45.23044846044812],
    ),
    (
        0.9988548424860989,
        1,
        [0.9988548424860989, -0.0011458137077783202],
    ),
    (
        7.935607910517712e-11,
        34_322_178_129,
        [5.2083940923821336e-12, -25.980749543304867],
    ),
    (
        6.774633622513569e-5,
        3562,
        [5.322443019062642e-5, -9.840993052913687],
    ),
    (
        0.9999999961188603,
        10,
        [1.998174990510263e-76, -174.3042328083183],
    ),
    (
        3.106231930128618e-12,
        18_092_530_252,
        [2.9364776898511804e-12, -26.553810317507644],
    ),
    (
        9.13718108566193e-14,
        61_156_152_818_611,
        [3.4197713109250585e-16, -35.61178780721656],
    ),
    (0.9990719645316115, 182, [0.0, -1263.822678091224]),
];

/// (p, level, quantile).
const GEOMETRIC_QUANTILES: &[(f64, f64, u64)] = &[
    (0.3, 1e-300, 1),
    (0.3, 0.5, 2),
    (1e-5, 0.999, 690_773),
    (0.999, 1e-5, 1),
    (0.6347815932042845, 5e-323, 1),
    (0.9999997405230842, 0.43272890552348897, 1),
    (0.5893869860510739, 0.9999999999859045, 29),
    (0.7783438865487105, 0.7252943336473343, 1),
    (0.9999187694640974, 0.9999999999999992, 4),
    (0.02466828526230562, 0.9999992494449814, 565),
    (2.2329812580317707e-13, 2e-323, 1),
    (0.9999999999948093, 0.41535299620670807, 1),
];

/// (r, p, failures, [pmf, ln pmf]).
const NEGATIVE_BINOMIAL: &[(f64, f64, u64, [f64; 2])] = &[
    (2.5, 0.3, 0, [0.049295030175464945, -3.00993201081484]),
    (2.5, 0.3, 1, [0.08626630280706366, -2.4503162228794175]),
    (1e-300, 0.5, 3, [4.166666666666667e-302, -693.9535817285616]),
    (
        1000000.0,
        1e-10,
        10_000_000_000_012_345,
        [3.9894224713580235e-14, -30.85254482551184],
    ),
    (
        1000000000000000.0,
        0.5,
        1_000_000_000_000_003,
        [8.920620580763815e-9, -18.534900320939993],
    ),
    (3.0, 1.0, 0, [1.0, 0.0]),
    (3.0, 1.0, 2, [0.0, f64::NEG_INFINITY]),
    (3.0, 0.0, 2, [0.0, f64::NEG_INFINITY]),
    (
        1.0,
        1e-18,
        18_446_744_073_709_551_615,
        [9.742733871579264e-27, -59.893275747602374],
    ),
    (
        7.0,
        0.999999,
        4,
        [2.0999853002856454e-22, -49.914941701028106],
    ),
    (
        2.866133260858869e-257,
        0.11607098672869143,
        0,
        [1.0, -6.1723708008777635e-257],
    ),
    (
        0.03654627872718545,
        0.9895414678246771,
        0,
        [0.9996158405977219, -0.0003842332104046415],
    ),
    (
        2.8859041563979655e-63,
        0.999988434671621,
        0,
        [1.0, -3.3376622245181268e-68],
    ),
    (
        7.238764159341145e-167,
        0.00014430797089390787,
        0,
        [1.0, -6.401645136073236e-166],
    ),
    (
        5.0,
        0.5588229424574717,
        18,
        [0.00015981517910123135, -8.741492541025343],
    ),
    (
        5874505371701.057,
        0.7512461342953622,
        1_945_158_422_338,
        [3.987649910430017e-33, -74.60210600630705],
    ),
    (
        0.24111570936628274,
        4.23783881234036e-14,
        12_229_869_568_354,
        [1.103252096375014e-14, -32.13792903256963],
    ),
    (
        0.15010484686652384,
        0.999999454636164,
        0,
        [0.999999918138226, -8.186177740851735e-8],
    ),
    (
        2.688228810460611e-32,
        1.1241006711774263e-6,
        0,
        [1.0, -3.6824775601961276e-31],
    ),
    (
        1.7540411086723455,
        0.999999999999987,
        0,
        [0.9999999999999772, -2.278430885234892e-14],
    ),
    (
        29.314631008696793,
        0.5388246378758313,
        0,
        [1.341161150582333e-8, -18.127144974924846],
    ),
    (
        1.945711758353009e-55,
        1.501607338209638e-8,
        0,
        [1.0, -3.505033306363061e-54],
    ),
    (
        14.0,
        5.192722990707683e-14,
        295_793_850_890_379,
        [4.714696364696523e-15, -32.98809187863027],
    ),
    (
        239.91617467864893,
        0.28210468088633955,
        690,
        [0.001981971326220589, -6.223663310272538],
    ),
    (
        59.785984346047705,
        0.3792141133503014,
        229,
        [2.7994131895928613e-11, -24.29902620286269],
    ),
    (
        129283363474462.5,
        0.9999999996835549,
        43042,
        [3.893025610961829e-27, -60.8106108635113],
    ),
];

/// ([N, K, n, x], [pmf, ln pmf, cdf, sf]).
const HYPERGEOMETRIC: &[([u64; 4], [f64; 4])] = &[
    (
        [56, 28, 28, 14],
        [
            0.21040746443580785,
            -1.5587093213913876,
            0.6052037322179039,
            0.3947962677820961,
        ],
    ),
    (
        [57, 28, 28, 14],
        [
            0.20696219601229754,
            -1.5752191303552,
            0.6534374901470482,
            0.34656250985295184,
        ],
    ),
    ([57, 57, 28, 28], [1.0, 0.0, 1.0, 0.0]),
    ([56, 10, 50, 3], [0.0, f64::NEG_INFINITY, 0.0, 1.0]),
    (
        [1900, 1000, 700, 368],
        [
            0.03795160236675016,
            -3.2714435529290973,
            0.5029119772898911,
            0.49708802271010893,
        ],
    ),
    ([1900, 1000, 700, 0], [0.0, -773.1514231352658, 0.0, 1.0]),
    (
        [1_000_000_000_000_000_000, 500_000_000_000_000_000, 50, 25],
        [
            0.11227517265921705,
            -2.1868025221852734,
            0.5561375863296085,
            0.4438624136703915,
        ],
    ),
    (
        [1_000_000_000_000_000_000, 500_000_000_000_000_000, 50, 50],
        [8.881784197001241e-16, -34.657359027997266, 1.0, 0.0],
    ),
    (
        [
            18_446_744_073_709_551_615,
            9_223_372_036_854_775_807,
            1_000_000,
            500_123,
        ],
        [
            0.0007741035934421325,
            -7.1638048516740405,
            0.5975458804841608,
            0.4024541195158392,
        ],
    ),
    (
        [
            18_446_744_073_709_551_615,
            18_446_744_073_709_551_615,
            18_446_744_073_709_551_615,
            18_446_744_073_709_551_615,
        ],
        [1.0, 0.0, 1.0, 0.0],
    ),
    (
        [
            18_446_744_073_709_551_615,
            18_446_744_073_709_551_612,
            18_446_744_073_709_551_613,
            18_446_744_073_709_551_610,
        ],
        [1.0, -3.2526065174565133e-19, 1.0, 3.2526065174565133e-19],
    ),
    (
        [18_446_744_073_709_551_615, 5, 7, 0],
        [1.0, -1.8973538018496328e-18, 1.0, 1.8973538018496328e-18],
    ),
    (
        [
            18_446_744_073_709_551_615,
            18_446_744_073_709_551_614,
            18_446_744_073_709_551_614,
            18_446_744_073_709_551_613,
        ],
        [1.0, -5.421010862427522e-20, 1.0, 5.421010862427522e-20],
    ),
    (
        [100, 60, 70, 30],
        [
            4.026392935773107e-9,
            -19.33039491494511,
            4.026392935773107e-9,
            0.9999999959736071,
        ],
    ),
    ([100, 60, 70, 29], [0.0, f64::NEG_INFINITY, 0.0, 1.0]),
    (
        [100, 60, 70, 60],
        [2.8859142075440875e-17, -38.08410484810466, 1.0, 0.0],
    ),
    ([100, 60, 70, 61], [0.0, f64::NEG_INFINITY, 1.0, 0.0]),
    (
        [5000, 40, 3000, 0],
        [
            9.54613711147022e-17,
            -36.88780999918019,
            9.54613711147022e-17,
            0.9999999999999999,
        ],
    ),
    (
        [5000, 40, 3000, 40],
        [1.2038257787280477e-9, -20.53776120258325, 1.0, 0.0],
    ),
    (
        [5000, 40, 3000, 24],
        [
            0.1284262063073866,
            -2.0524008095844515,
            0.5600884445278503,
            0.4399115554721496,
        ],
    ),
    (
        [1_000_000, 100_000, 100_000, 10400],
        [
            2.482715740528334e-7,
            -15.208742633253975,
            0.9999952470108326,
            4.7529891673670256e-6,
        ],
    ),
    (
        [38_533_486_700, 368_500_881, 6_956_816, 70560],
        [
            4.5713563074425895e-56,
            -127.42495526179403,
            1.0,
            7.434975758649531e-55,
        ],
    ),
    (
        [7881, 1, 584, 0],
        [
            0.9258977287146302,
            -0.07699149458802945,
            0.9258977287146302,
            0.07410227128536988,
        ],
    ),
    (
        [325, 153, 141, 70],
        [
            0.06426944127011817,
            -2.7446710131155205,
            0.8223034677462457,
            0.17769653225375423,
        ],
    ),
    (
        [111, 70, 10, 7],
        [
            0.24793750026977096,
            -1.3945785796195278,
            0.7903771003523585,
            0.20962289964764147,
        ],
    ),
    (
        [2793, 531, 446, 94],
        [
            0.02479251305109285,
            -3.697213564491191,
            0.8984020405859945,
            0.10159795941400555,
        ],
    ),
    (
        [915, 375, 776, 288],
        [
            1.345399112200816e-8,
            -18.12399003722071,
            2.0441661080598722e-8,
            0.999999979558339,
        ],
    ),
    (
        [101_620, 61196, 26924, 16152],
        [
            0.0038738361682046007,
            -5.553510004978161,
            0.18684469653600536,
            0.8131553034639947,
        ],
    ),
    (
        [132_531_370, 57_092_684, 3, 0],
        [
            0.1844277534472152,
            -1.6904974724210102,
            0.1844277534472152,
            0.8155722465527848,
        ],
    ),
    (
        [91, 4, 36, 0],
        [
            0.1276083467094703,
            -2.058789497127167,
            0.1276083467094703,
            0.8723916532905297,
        ],
    ),
    (
        [47_287_544, 80, 36_740_813, 0],
        [
            7.406069199857745e-53,
            -120.03471010248055,
            7.406069199857745e-53,
            1.0,
        ],
    ),
    (
        [1_454_321_091_040_427_008, 63_625_595_991_255, 3, 0],
        [
            0.9998687577052022,
            -0.00013125090782137495,
            0.9998687577052022,
            0.00013124229479779948,
        ],
    ),
    (
        [398_408_436, 335_474_270, 2_078_430, 1_755_325],
        [
            2.200179467603171e-25,
            -56.776088391630765,
            1.0,
            1.1312176031598575e-23,
        ],
    ),
    (
        [83, 73, 57, 47],
        [
            0.01775374991115384,
            -4.031158522773296,
            0.01775374991115384,
            0.9822462500888461,
        ],
    ),
    (
        [111, 81, 37, 32],
        [
            0.013329565295660045,
            -4.317770756301511,
            0.9952726586993602,
            0.004727341300639811,
        ],
    ),
    (
        [1_008_375, 31, 521_372, 14],
        [
            0.10948877488380478,
            -2.2119332474570133,
            0.29127495869650194,
            0.7087250413034981,
        ],
    ),
    (
        [148_757, 38, 219, 0],
        [
            0.9455469128259805,
            -0.05599177516476357,
            0.9455469128259805,
            0.05445308717401948,
        ],
    ),
    (
        [119, 64, 87, 32],
        [
            1.8232790879086115e-11,
            -24.72779944630126,
            1.8232790879086115e-11,
            0.9999999999817673,
        ],
    ),
    (
        [565, 305, 243, 0],
        [
            1.1638078701533393e-140,
            -322.2102157434868,
            1.1638078701533393e-140,
            1.0,
        ],
    ),
    (
        [237_405_710_522_009, 217_416, 20_994_264, 1],
        [
            0.018860406773542063,
            -3.9706904339530995,
            0.9998175231237878,
            0.0001824768762122183,
        ],
    ),
    (
        [7_049_589_920_201_907_200, 6, 5_735_664_831_620_857_856, 6],
        [0.2900811197882243, -1.2375946717092454, 1.0, 0.0],
    ),
];

/// ([N, K, n, x], [pmf, ln pmf]).
const HYPERGEOMETRIC_PMF: &[([u64; 4], [f64; 2])] = &[
    (
        [
            18_446_744_073_709_551_615,
            9_223_372_036_854_775_807,
            9_223_372_036_854_775_807,
            4_611_686_018_427_387_903,
        ],
        [3.7154395170643246e-10, -21.713353950003032],
    ),
    (
        [
            18_446_744_073_709_551_615,
            9_223_372_036_854_775_807,
            9_223_372_036_854_775_807,
            4_611_686_021_427_387_903,
        ],
        [7.497272934057468e-12, -25.616481770300325],
    ),
    (
        [
            1_000_000_000_000_000,
            100_000_000_000_000,
            100_000_000_000_000,
            10_000_005_000_000,
        ],
        [2.995435862686254e-8, -17.32359099286116],
    ),
];

/// ([N, K, n], level, quantile).
const HYPERGEOMETRIC_QUANTILES: &[([u64; 3], f64, u64)] = &[
    (
        [1_000_000_000_000_000_000, 500_000_000_000_000_000, 50],
        0.4,
        24,
    ),
    ([1900, 1000, 700], 0.9, 382),
    ([156_570, 37061, 55569], 0.999999278289634, 13542),
    ([360_672, 184_332, 28404], 3.058890964660722e-247, 11807),
    ([792_029_797, 225_828_556, 41243], 0.9999999982743545, 12304),
    ([9_903_008, 351_777, 65643], 0.9999999999998532, 2685),
    ([87023, 543, 43069], 5.300646524079076e-216, 0),
];

/// ([min, max, x], [pmf, ln pmf, cdf, sf]).
const UNIFORM: &[([i64; 3], [f64; 4])] = &[
    (
        [-9_223_372_036_854_775_808, 9_223_372_036_854_775_807, 0],
        [5.421010862427522e-20, -44.3614195558365, 0.5, 0.5],
    ),
    (
        [
            -9_223_372_036_854_775_808,
            9_223_372_036_854_775_807,
            -9_223_372_036_854_775_808,
        ],
        [
            5.421010862427522e-20,
            -44.3614195558365,
            5.421010862427522e-20,
            1.0,
        ],
    ),
    (
        [
            -9_223_372_036_854_775_808,
            9_223_372_036_854_775_807,
            9_223_372_036_854_775_807,
        ],
        [5.421010862427522e-20, -44.3614195558365, 1.0, 0.0],
    ),
    ([3, 3, 3], [1.0, 0.0, 1.0, 0.0]),
    ([3, 3, 2], [0.0, f64::NEG_INFINITY, 0.0, 1.0]),
    ([3, 3, 4], [0.0, f64::NEG_INFINITY, 1.0, 0.0]),
    (
        [
            4_611_686_018_427_387_904,
            4_611_686_018_427_392_000,
            4_611_686_018_427_387_905,
        ],
        [
            0.000244081034903588,
            -8.318010277546872,
            0.000488162069807176,
            0.9995118379301928,
        ],
    ),
    (
        [-9_223_372_036_854_775_808, -1, -7],
        [
            1.0842021724855044e-19,
            -43.66827237527655,
            1.0,
            6.505213034913027e-19,
        ],
    ),
    (
        [1, 6, 4],
        [
            0.16666666666666666,
            -1.791759469228055,
            0.6666666666666666,
            0.3333333333333333,
        ],
    ),
    (
        [-10_360_597_101, 3_575_798_025_997, 678_391_996_312],
        [
            2.7884990740756587e-13,
            -28.908102724126223,
            0.19205859690021476,
            0.8079414030997852,
        ],
    ),
    (
        [82_006_260, 82_006_684, 82_006_590],
        [
            0.002352941176470588,
            -6.052089168924417,
            0.7788235294117647,
            0.2211764705882353,
        ],
    ),
    (
        [
            -6_369_019_993_575_223,
            -6_369_015_660_622_651,
            -6_369_015_660_622_651,
        ],
        [2.3078950972861248e-10, -22.18951503411001, 1.0, 0.0],
    ),
    (
        [-1_877_614_742, -1_877_609_968, -1_877_612_628],
        [
            0.0002094240837696335,
            -8.471149252914831,
            0.44293193717277485,
            0.5570680628272251,
        ],
    ),
    (
        [-486_463_373, 5_507_649_322_833, 4_773_539_246_117],
        [
            1.8154962746272777e-13,
            -29.337247349034115,
            0.8667225890555756,
            0.1332774109444243,
        ],
    ),
    (
        [
            1_184_045_322_128_430,
            1_184_045_322_174_623,
            1_184_045_322_168_774,
        ],
        [
            2.1647833051911505e-5,
            -10.740605198506104,
            0.8733818244793696,
            0.12661817552063037,
        ],
    ),
    (
        [
            -1_490_746_565_104_764_160,
            -1_490_746_545_159_942_467,
            -1_490_746_551_577_406_139,
        ],
        [
            5.013832739857634e-11,
            -23.716235382379136,
            0.678239105344794,
            0.3217608946552059,
        ],
    ),
    (
        [-39, 2_315_482_524_849_480, 694_341_190_824_806],
        [
            4.318754252161711e-16,
            -35.37839449478979,
            0.299868897032583,
            0.700131102967417,
        ],
    ),
];

/// (min, max, level, quantile).
const UNIFORM_QUANTILES: &[(i64, i64, f64, i64)] = &[
    (
        -9_223_372_036_854_775_808,
        9_223_372_036_854_775_807,
        1e-300,
        -9_223_372_036_854_775_808,
    ),
    (1, 10, 0.35, 4),
    (
        -9_223_372_036_854_775_808,
        -9_223_372_036_854_775_709,
        0.351,
        -9_223_372_036_854_775_773,
    ),
    (
        4_611_686_018_427_387_904,
        4_611_686_018_427_392_000,
        0.1,
        4_611_686_018_427_388_313,
    ),
    (-8, 20457, 2.55135697e-316, -8),
    (
        -1_490_746_565_104_764_160,
        -1_490_746_545_159_942_467,
        2.301596880821037e-151,
        -1_490_746_565_104_764_160,
    ),
    (
        -48_749_146,
        20_323_976_954_150_730,
        0.9999999999998856,
        20_323_976_954_148_406,
    ),
    (
        -39,
        2_315_482_524_849_480,
        0.9999999999999888,
        2_315_482_524_849_455,
    ),
    (-248, 7_522_496_952, 0.9990455517196094, 7_515_317_118),
    (
        -5_226_950_869_962,
        -5_226_943_266_098,
        2.274124531167e-311,
        -5_226_950_869_962,
    ),
    (
        1_184_045_322_128_430,
        1_184_045_322_174_623,
        0.44261729455155874,
        1_184_045_322_148_876,
    ),
    (
        11_351_644_636_787,
        11_592_063_214_942,
        4.057798994013494e-262,
        11_351_644_636_787,
    ),
];

/// (weights, category, [pmf, ln pmf, cdf, sf]).
const CATEGORICAL: &[(&[f64], u64, [f64; 4])] = &[
    (&[1.0, 2.0, 3.0, 4.0], 0, [0.1, -LN_10, 0.1, 0.9]),
    (
        &[1.0, 2.0, 3.0, 4.0],
        2,
        [0.3, -1.203972804325936, 0.6, 0.4],
    ),
    (
        &[1.0, 2.0, 3.0, 4.0],
        3,
        [0.4, -0.9162907318741551, 1.0, 0.0],
    ),
    (&[1.0, 2.0, 3.0, 4.0], 4, [0.0, f64::NEG_INFINITY, 1.0, 0.0]),
    (&[1e308, 1e308], 1, [0.5, -LN_2, 1.0, 0.0]),
    (
        &[1.5e308, 3e-309, 1.5e308],
        1,
        [0.0, -1420.695002377326, 0.5, 0.5],
    ),
    (&[1.0, 1e-20], 0, [1.0, -1e-20, 1.0, 1e-20]),
    (&[1.0, 1e-20], 1, [1e-20, -46.051701859880914, 1.0, 0.0]),
    (&[1e-20, 1.0], 1, [1.0, -1e-20, 1.0, 0.0]),
    (&[1e-300, 1e300], 0, [0.0, -1381.5510557964274, 0.0, 1.0]),
    (
        &[5e-324, 0.0, 5e-324],
        1,
        [0.0, f64::NEG_INFINITY, 0.5, 0.5],
    ),
    (&[5e-324, 0.0, 5e-324], 0, [0.5, -LN_2, 0.5, 0.5]),
    (
        &[7e-290, 3e-290, 1e-310],
        2,
        [9.999999999999969e-22, -48.354286952874965, 1.0, 0.0],
    ),
    (
        &[1e-271, 3e-271, 2e-288],
        2,
        [5e-18, -39.837093761458725, 1.0, 0.0],
    ),
    (
        &[
            5.914355455719994e-9,
            1.475650037216629e-12,
            2.683890327493058e23,
            472.34239377950325,
        ],
        0,
        [
            2.2036501995386736e-32,
            -72.89260780875789,
            2.2036501995386736e-32,
            1.0,
        ],
    ),
    (
        &[
            8.95148676877063e-20,
            4.432782572911656e-15,
            52.04333532660583,
            3.168762748455734e-5,
        ],
        1,
        [
            8.517478455418413e-17,
            -37.00182623979796,
            8.517650455949555e-17,
            0.9999999999999999,
        ],
    ),
    (&[0.0126092194912726], 0, [1.0, 0.0, 1.0, 0.0]),
    (
        &[3.0, 0.0, 2.0, 1.0, 2.0],
        1,
        [0.0, f64::NEG_INFINITY, 0.375, 0.625],
    ),
    (
        &[
            1.971119828363037e-309,
            8.478078409415324e307,
            0.00012017716961525207,
            1.492650505326695e-309,
            7.660067417940577e307,
        ],
        1_000_000,
        [0.0, f64::NEG_INFINITY, 1.0, 0.0],
    ),
    (
        &[
            9.03886543717803e307,
            1.2939562577433001e24,
            2.4104237456957977e19,
            22836750.36368381,
        ],
        1_000_000,
        [0.0, f64::NEG_INFINITY, 1.0, 0.0],
    ),
    (
        &[
            0.0,
            2.8315183125921643e-23,
            1908263033885852.2,
            5.988451864679818e-13,
        ],
        0,
        [0.0, f64::NEG_INFINITY, 0.0, 1.0],
    ),
    (
        &[
            4743215794191573.0,
            3.1105159099842256e307,
            4.24756138642591e-309,
            0.0021646331106528064,
            5.1003060208005126e-20,
        ],
        1,
        [1.0, -1.5248968118011096e-292, 1.0, 6.959080658307e-311],
    ),
    (
        &[9.831429184034596e61, 6.340392715784793e-71],
        2,
        [0.0, f64::NEG_INFINITY, 1.0, 0.0],
    ),
    (
        &[998275772114.2865, 1.4378263876146837e-20],
        0,
        [1.0, -1.4403098099530715e-32, 1.0, 1.4403098099530715e-32],
    ),
    (
        &[8.964662408202638e307, 5.831840504702429e-7],
        1,
        [6.50536544e-315, -723.4416770038059, 1.0, 0.0],
    ),
    (
        &[2.882896906537794e-12, 0.0, 8640.76627968224],
        1_000_000,
        [0.0, f64::NEG_INFINITY, 1.0, 0.0],
    ),
    (
        &[1.462990951073948e173, 8.297633656286809e-27],
        10,
        [0.0, f64::NEG_INFINITY, 1.0, 0.0],
    ),
    (
        &[
            8.241646790020025e250,
            7.396151929861391e-34,
            5.267603208377092e219,
            4.770429528122038e-141,
        ],
        2,
        [6.391444989799537e-32, -71.82776259999525, 1.0, 0.0],
    ),
    (
        &[
            6.4388708120782726e22,
            0.0013469186694477307,
            30499774.944623657,
        ],
        10,
        [0.0, f64::NEG_INFINITY, 1.0, 0.0],
    ),
    (
        &[
            4.067496825270992e-24,
            1.723043050532175e308,
            2.918651586566618e17,
            4.072750581219987e-15,
            2.722434333712443,
        ],
        1_000_000,
        [0.0, f64::NEG_INFINITY, 1.0, 0.0],
    ),
];

/// (weights, level, quantile).
const CATEGORICAL_QUANTILES: &[(&[f64], f64, u64)] = &[
    (&[1.0, 1e-20, 2.0], 0.3, 0),
    (&[1.0, 1.0, 0.0], 1.0, 1),
    (&[0.0, 1.0, 1e-300], 1.0, 2),
    (&[0.0, 1.0, 1.0], 0.0, 0),
    (&[1.0, 1.0, 0.0], 0.51, 1),
    (&[1.0, 1e-10, 1e-10], 0.99999999995, 2),
    (&[1.0, 3.0, 1.0], 0.7999, 1),
    (
        &[
            8.95148676877063e-20,
            4.432782572911656e-15,
            52.04333532660583,
            3.168762748455734e-5,
        ],
        3.382496120725807e-51,
        0,
    ),
    (
        &[
            1.971119828363037e-309,
            8.478078409415324e307,
            0.00012017716961525207,
            1.492650505326695e-309,
            7.660067417940577e307,
        ],
        0.0,
        0,
    ),
    (
        &[
            9.03886543717803e307,
            1.2939562577433001e24,
            2.4104237456957977e19,
            22836750.36368381,
        ],
        1.3947006002606846e-203,
        0,
    ),
    (
        &[
            5.914355455719994e-9,
            1.475650037216629e-12,
            2.683890327493058e23,
            472.34239377950325,
        ],
        2.3250950048404224e-296,
        0,
    ),
    (&[3.0, 0.0, 2.0, 1.0, 2.0], 0.999991971947997, 4),
    (&[0.0126092194912726], 2.906880202400483e-73, 0),
    (
        &[
            0.0,
            2.8315183125921643e-23,
            1908263033885852.2,
            5.988451864679818e-13,
        ],
        0.0,
        0,
    ),
    (
        &[
            4743215794191573.0,
            3.1105159099842256e307,
            4.24756138642591e-309,
            0.0021646331106528064,
            5.1003060208005126e-20,
        ],
        0.7242446315245733,
        1,
    ),
    (
        &[9.831429184034596e61, 6.340392715784793e-71],
        0.9999999999934258,
        0,
    ),
    (&[998275772114.2865, 1.4378263876146837e-20], 1.0, 1),
    (&[8.964662408202638e307, 5.831840504702429e-7], 1.0, 1),
    (
        &[2.882896906537794e-12, 0.0, 8640.76627968224],
        1.4987883719872803e-181,
        0,
    ),
    (&[1.462990951073948e173, 8.297633656286809e-27], 1.0, 1),
    (
        &[
            8.241646790020025e250,
            7.396151929861391e-34,
            5.267603208377092e219,
            4.770429528122038e-141,
        ],
        0.5197405149396181,
        0,
    ),
    (
        &[
            6.4388708120782726e22,
            0.0013469186694477307,
            30499774.944623657,
        ],
        1.0,
        2,
    ),
    (
        &[
            4.067496825270992e-24,
            1.723043050532175e308,
            2.918651586566618e17,
            4.072750581219987e-15,
            2.722434333712443,
        ],
        0.9999998982005528,
        1,
    ),
];

/// (weights, n, counts, [pmf, ln pmf]).
type MultinomialRow = (&'static [f64], u64, &'static [u64], [f64; 2]);

/// See [`MultinomialRow`].
const MULTINOMIAL: &[MultinomialRow] = &[
    (
        &[0.3, 0.7],
        1000,
        &[314, 686],
        [0.017109129819617687, -4.068143050371482],
    ),
    (
        &[0.3, 0.7],
        100_000_000,
        &[30_000_000, 70_000_000],
        [8.70563424822216e-5, -9.348955034183442],
    ),
    (
        &[1.0, 1e-20],
        100_000_000,
        &[100_000_000, 0],
        [0.999999999999, -1e-12],
    ),
    (
        &[1.0, 1e-20],
        100_000_000,
        &[99_999_999, 1],
        [9.99999999999e-13, -27.63102111592955],
    ),
    (&[1e-200, 1e200], 1, &[1, 0], [0.0, -921.0340371976183]),
    (
        &[1e308, 1e308, 1e308],
        4,
        &[1, 2, 1],
        [0.14814814814814814, -1.9095425048844386],
    ),
    (
        &[1.5e308, 3e-309, 1.5e308],
        3,
        &[1, 1, 1],
        [0.0, -1420.289537269218],
    ),
    (
        &[1.5e308, 3e-309, 1.5e308],
        3,
        &[1, 0, 2],
        [0.375, -0.9808292530117262],
    ),
    (
        &[1e-300, 100000000.0],
        100_000_000,
        &[0, 100_000_000],
        [1.0, -1e-300],
    ),
    (
        &[1e-320, 2e-320],
        3,
        &[1, 2],
        [0.4444444444444444, -0.8109302162163288],
    ),
    (&[1.0, 0.0], 3, &[2, 1], [0.0, f64::NEG_INFINITY]),
    (&[1.0, 0.0], 3, &[3, 0], [1.0, 0.0]),
    (
        &[1.0, 1.0],
        0,
        &[9_223_372_036_854_775_808, 9_223_372_036_854_775_808],
        [0.0, f64::NEG_INFINITY],
    ),
    (&[1.0, 1.0], 3, &[1, 1], [0.0, f64::NEG_INFINITY]),
    (
        &[1.0, 3.0],
        18_446_744_073_709_551_615,
        &[4_611_686_018_427_387_903, 13_835_058_055_282_163_712],
        [2.1451100053348608e-10, -22.262660094337086],
    ),
    (
        &[
            1389647340427346.8,
            6.612848556086159e307,
            2.073320691618885e-20,
            2.687750477252469e-14,
        ],
        2,
        &[0, 2, 0, 0],
        [1.0, -4.2028706045245205e-293],
    ),
    (
        &[
            3093745924.6325006,
            279882312.93667,
            8.49643954884991e17,
            1.137029310885677e-19,
            96840244688237.95,
        ],
        628_892,
        &[0, 0, 628_821, 0, 71],
        [0.047026364542991854, -3.05704688682121],
    ),
    (
        &[
            2.293758465605685e-237,
            9.299424237362817e-42,
            3.242541363018515e183,
            3.323929365173877e-204,
        ],
        12,
        &[0, 0, 12, 0],
        [1.0, -3.4415317602755463e-224],
    ),
    (
        &[
            5.689321292865597e-11,
            117.14258806779971,
            1.2615370383864676e-21,
            16542827503.112919,
            3.2642224912336345e-15,
        ],
        2_099_779_350_887_754,
        &[0, 14_868_896, 0, 2_099_779_336_018_858, 0],
        [0.00010345883070888747, -9.176336795319315],
    ),
    (
        &[1.5172154669781598e86, 1.0],
        4,
        &[4, 0],
        [1.0, -2.636408662486684e-86],
    ),
    (
        &[1.2532432051020196e16, 1.0],
        13,
        &[13, 0],
        [0.999999999999999, -1.037308636270782e-15],
    ),
    (
        &[0.0, 2.0, 2.0],
        56054,
        &[0, 28027, 28027],
        [0.0033700381708067525, -5.692831208033125],
    ),
    (
        &[0.0, 0.0, 4.255553975945178e22],
        18,
        &[0, 0, 18],
        [1.0, 0.0],
    ),
    (
        &[
            160134615668.91614,
            2.128783331187775,
            0.0,
            3.9011722483139465e-23,
            2.468177562832916e-17,
        ],
        180_348,
        &[180_348, 0, 0, 0, 0],
        [0.9999976025086494, -2.3974942245109114e-6],
    ),
    (
        &[
            4436.478778859153,
            2.368539655359464e-22,
            0.0003990988604226278,
        ],
        63,
        &[63, 0, 0],
        [0.999994332632459, -5.667383600596872e-6],
    ),
    (
        &[
            15219604454625.271,
            8.084932894948764,
            7868966794078.83,
            9039922.815616544,
        ],
        68_636_870_682,
        &[45_244_272_699, 0, 23_392_571_167, 26816],
        [7.183971157222113e-9, -18.751413520817863],
    ),
    (&[0.0, 2.0], 9, &[0, 9], [1.0, 0.0]),
    (
        &[6.526601987610486e-15, 212880779123841.5],
        16,
        &[0, 16],
        [1.0, -4.905357460243937e-28],
    ),
    (
        &[0.016615926322727376, 1.0],
        94_257_897_583_280_224,
        &[1_540_584_069_039_578, 92_717_313_514_240_646],
        [9.14962954111775e-9, -18.50955244578815],
    ),
    (
        &[
            0.01063118885187061,
            2.8475375541520878,
            139320773553.1068,
            1.3589938519800911e24,
            14.828604733162637,
        ],
        56_803_217_706,
        &[0, 0, 0, 56_803_217_706, 0],
        [0.994193593771832, -0.00582332894337895],
    ),
    (
        &[0.0, 0.0002096080599910804],
        2_454_835,
        &[0, 2_454_835],
        [1.0, 0.0],
    ),
    (
        &[
            1.2942470965992074e-13,
            1.210820314516742e-19,
            7.432022618413668e307,
        ],
        15,
        &[0, 0, 15],
        [1.0, -2.612e-320],
    ),
    (
        &[
            162678936435.28534,
            4.7086932599976634e-23,
            4.208276816167699e-17,
        ],
        13,
        &[13, 0, 0],
        [1.0, -3.3629221472661586e-27],
    ),
];

/// (sample, level, quantile).
const EMPIRICAL_QUANTILES: &[(&[f64], f64, f64)] = &[
    (&[3.0, 1.0, 2.0, 2.0], 0.25, 1.0),
    (&[3.0, 1.0, 2.0, 2.0], 0.26, 2.0),
    (&[3.0, 1.0, 2.0, 2.0], 0.75, 2.0),
    (&[3.0, 1.0, 2.0, 2.0], 1.0, 3.0),
    (&[3.0, 1.0, 2.0, 2.0], 0.0, 1.0),
    (
        &[f64::NEG_INFINITY, 5.0, f64::INFINITY],
        0.2,
        f64::NEG_INFINITY,
    ),
    (&[f64::NEG_INFINITY, 5.0, f64::INFINITY], 0.5, 5.0),
    (&[7.640690942961605], 0.9998081600489857, 7.640690942961605),
    (
        &[
            -3.3230021388720203,
            1.8538541686696246e194,
            5e-324,
            -4.536452851472546e-288,
            6.669539693601404,
        ],
        0.1710885901194359,
        -3.3230021388720203,
    ),
    (
        &[1.7976931348623157e308, -2.091758506486792e280],
        0.0909480371180923,
        -2.091758506486792e280,
    ),
    (&[-5.0, 3.0, -2.0], 0.0, -5.0),
    (&[-2.7903504641005687e-97, 0.0], 0.6897008605563502, 0.0),
    (
        &[1.7976931348623157e308],
        0.15615697294812803,
        1.7976931348623157e308,
    ),
    (
        &[2.0, 6.822116577229835, 1.872987e-317],
        3.851753323001603e-277,
        1.872987e-317,
    ),
    (
        &[2.0, 1.7976931348623157e308, -9.121275586382806, 3.0],
        2.8270569709550475e-240,
        -9.121275586382806,
    ),
    (&[0.11489889126373143, 1.0, -1.0, -2.0, 0.0], 0.0, -2.0),
    (
        &[4.545244512552536, 3.566568862274522],
        0.9137344085699848,
        4.545244512552536,
    ),
    (
        &[-1.3423500570299746e246],
        6.671433974453612e-158,
        -1.3423500570299746e246,
    ),
    (
        &[1.7976931348623157e308, -1.0297412748200312, 5e-324],
        0.9999999426112777,
        1.7976931348623157e308,
    ),
    (
        &[3.078338521874268e77, 5e-324, -1.0],
        0.9999999262870843,
        3.078338521874268e77,
    ),
    (&[1.0, f64::INFINITY], 0.5878078363672466, f64::INFINITY),
];

/// n, k, ln C(n, k): `random.Random(12708)`.
const LN_BINOMIAL: &[(u64, u64, f64)] = &[
    (0, 0, 0.0),
    (1, 0, 0.0),
    (5, 5, 0.0),
    (1, 1, 0.0),
    (2, 1, LN_2),
    (61, 30, 39.988587385699425),
    (62, 31, 40.68173456625937),
    (1029, 514, 709.5537576845187),
    (1030, 515, 710.2469048650786),
    (1500, 3, 20.14590058004201),
    (1500, 1497, 20.14590058004201),
    (1000000000, 2, 40.75338449233288),
    (1000000000000000000, 1, 41.44653167389282),
    (1000000000000000000, 999999999999999999, 41.44653167389282),
    (18446744073709551615, 1, 44.3614195558365),
    (18446744073709551615, 18446744073709551614, 44.3614195558365),
    (18446744073709551615, 2, 88.02969193111305),
    (
        18446744073709551615,
        9223372036854775808,
        1.2786308645202655e19,
    ),
    (18446744073709551615, 16, 679.1108527873033),
    (18446744073709551615, 17, 720.6390589990837),
    (18446744073709551615, 18, 762.110106797024),
    (1675795513, 8028, 106356.4395475132),
    (443540631660646, 83613907, 1378299159.809398),
    (
        8409816154032960512,
        795288820135949440,
        2.6320886431963116e18,
    ),
    (12192296, 51167, 331113.91733309574),
    (73851325096229456, 5471, 170873.87773202924),
    (156472, 28, 267.0055470116907),
    (23581867013126, 23580892659494, 10809667874.397846),
    (241341932104, 241341928290, 72320.01822728287),
    (22, 13, 13.117190018630332),
    (770748735524, 769854423072, 6938507147.849097),
    (17, 8, 10.098643067310169),
    (42, 1, 3.7376696182833684),
    (3136963350870002176, 3136908282797555256, 658073759401467.6),
    (12686, 150, 811.3336662886396),
    (151239492767588384, 151239492767588382, 78.42213485964672),
    (17187903825246, 17185427402902, 24380561692.894043),
    (39, 14, 23.43693385492426),
    (57762314571171, 57762314555312, 365002.8521557496),
    (3526012848935279, 3466456323785239, 302100704959973.7),
    (2887839295543135744, 160350950, 3946904705.0463343),
];

/// Counts and their multinomial coefficient, from exact integers.
const MULTINOMIAL_COEFFICIENT: &[(&[u64], f64)] = &[
    (&[], 1.0),
    (&[0], 1.0),
    (&[7], 1.0),
    (&[0, 0, 3], 1.0),
    (
        &[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
        6402373705728000.0,
    ),
    (
        &[
            1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        ],
        1.5511210043330986e25,
    ),
    (&[170, 1], 171.0),
    (&[100, 71], 1.5635474518259883e49),
    (&[250, 250], 1.1674431578827768e149),
    (&[343, 343, 343], f64::INFINITY),
    (&[1000000000000, 1], 1000000000001.0),
    (&[1, 1000000000000000, 1], 1.000000000000003e30),
    (&[1000000000000000000, 1], 1e18),
    (&[18446744073709551614, 1], 1.8446744073709552e19),
    (&[18446744073709551615], 1.0),
    (
        &[4611686018427387904, 4611686018427387904, 1],
        f64::INFINITY,
    ),
    (&[55, 106, 114, 36], 4.892545627453249e170),
    (&[7, 994730275245, 0, 3, 12], 6.146086170518107e250),
    (&[2, 3, 78, 141, 8, 94], 2.144514292175826e169),
    (&[35, 43, 3, 7, 3, 4, 0], 3.79993194776706e48),
    (&[2, 35], 666.0),
    (&[28, 79, 13, 24, 66, 3, 7], 1.3165853595292415e144),
    (&[76, 1, 7], 348761164752.0),
    (&[23, 1, 4, 91, 7, 92], 9.014141016416663e106),
    (&[22, 73, 18916], 5.037516276587936e279),
    (&[31, 3, 1, 101, 3, 88], 1.248337204671304e108),
    (&[77, 3, 34, 98, 109, 12], 6.163476397121545e205),
    (&[3, 21, 16], 127212653739600.0),
    (&[18, 132, 35, 22], 1.3940394211556654e90),
    (&[2, 126, 0, 74, 9], 3.9208044107865906e75),
    (&[29193989356988, 2], 4.261445072880081e26),
    (&[76861322081311, 35, 131], f64::INFINITY),
];
