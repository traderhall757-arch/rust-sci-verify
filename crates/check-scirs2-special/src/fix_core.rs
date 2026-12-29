//! `scirs2_core_fix` where the datasets do not look: the changes from one method to another, the functions of the
//! chi-square distribution, the smallest probabilities, and the errors. The values are mpmath's, at 60 digits.

use scirs2_core_fix::numeric::gammainc::{
    chi2_cdf, chi2_isf, chi2_ppf, chi2_sf, gamma_prefix, gammainc, gammaincc, gammainccinv,
    gammaincinv, ln_gamma_prefix, regularized_gamma, standard_density, standard_quantile,
};

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;

/// Whether `value` is `expected`, but for `tolerance` relative to it.
#[track_caller]
fn close(value: f64, expected: f64, tolerance: f64) {
    assert!(
        (value - expected).abs() <= tolerance * expected.abs(),
        "{value:e}, not {expected:e}"
    );
}

/// Both tails and the density, also as the functions of the chi-square distribution with 2a degrees of freedom at 2z.
#[test]
fn tails_and_densities_in_every_way() {
    for (a, z, lower, upper, density) in [
        (
            3.0,
            4.0,
            0.7618966944464557,
            0.23810330555354434,
            0.14652511110987343,
        ),
        (
            0.1,
            1e-20,
            0.010511370061117775,
            0.9894886299388822,
            1.0511370061117776e17,
        ),
        // On both sides of the shapes 1/4, 10 and 100, where the method changes, and of z = 0.6 a and 1.4 a
        (
            0.24,
            0.7,
            0.8962547598690538,
            0.10374524013094619,
            0.1720265960245559,
        ),
        (
            0.26,
            0.7,
            0.8865751798779165,
            0.1134248201220835,
            0.18588121022195644,
        ),
        (
            9.99,
            3.0,
            0.001116730794537766,
            0.9988832692054622,
            0.0027318104004511634,
        ),
        (
            10.0,
            3.0,
            0.0011024881301154798,
            0.9988975118698845,
            0.002700503931560477,
        ),
        (
            99.0,
            70.0,
            0.0006272013626804282,
            0.9993727986373195,
            0.00027837211431933133,
        ),
        (
            100.0,
            60.0,
            1.4815276326460468e-6,
            0.9999985184723673,
            1.0216478351295635e-6,
        ),
        (
            100.0,
            59.0,
            7.332071286422984e-7,
            0.9999992667928713,
            5.25982222183987e-7,
        ),
        (
            100.0,
            141.0,
            0.9998819028305869,
            0.00011809716941316429,
            3.6911912680933494e-5,
        ),
        (
            200.0,
            190.0,
            0.2433474271006238,
            0.7566525728993762,
            0.022916927120254196,
        ),
        // Far out
        (
            50.0,
            20.0,
            1.245892607971938e-8,
            0.9999999875410739,
            1.9075471493600008e-8,
        ),
        (5.0, 60.0, 1.0, 5.060046065842574e-21, 4.728515811856121e-21),
        (
            1000.0,
            1390.0,
            1.0,
            1.3991687116787443e-28,
            3.9610596832886475e-29,
        ),
        (
            1000.0,
            2000.0,
            1.0,
            6.847349459614753e-136,
            3.430501706332743e-136,
        ),
        (
            30.0,
            700.0,
            1.0,
            3.7455417501517596e-253,
            3.5905998460698794e-253,
        ),
        (
            1e-5,
            1e-300,
            0.9931217807771996,
            0.0068782192228004375,
            9.931217807771996e294,
        ),
        // z / a is no normal number, or rounds to 0
        (12.0, 1e-320, 0.0, 1.0, 0.0),
        (10.0, 5e-324, 0.0, 1.0, 0.0),
        (1e15, 1e-310, 0.0, 1.0, 0.0),
    ] {
        for (p, q) in [
            (gammainc(a, z), gammaincc(a, z)),
            (chi2_cdf(2.0 * z, 2.0 * a), chi2_sf(2.0 * z, 2.0 * a)),
        ] {
            close(p, lower, 2e-14);
            close(q, upper, 2e-14);
        }
        close(standard_density(a, z), density, 2e-14);
        if density > 0.0 {
            close(gamma_prefix(a, z), density * z, 2e-14);
            close(ln_gamma_prefix(a, z), density.ln() + z.ln(), 2e-14);
        }
    }
    // 10 ln z - z - ln 9!
    close(ln_gamma_prefix(10.0, 5e-324), -7_457.202_546_693_894, 1e-15);
}

/// Quantiles from the middle, from tails with all their digits and from tails that have few.
#[test]
fn quantiles_of_every_size() {
    for (a, q, z) in [
        (3.0, 0.3, 3.6155676658659903),
        (3.0, 1.1e-290, 680.0083709606037),
        (3.0, 1e-290, 680.1039618534876),
        (3.0, 2e-291, 681.718134018144),
        (0.5, 5e-324, 740.5633273776781),
        (7000.0, 1e-320, 10707.085011432055),
    ] {
        close(gammainccinv(a, q), z, 1e-13);
        close(chi2_isf(q, 2.0 * a), 2.0 * z, 1e-13);
    }
    for (a, p, z) in [
        (3.0, 0.3, 1.9137757941270626),
        (3.0, 1e-290, 3.914867641168864e-97),
        (2000.0, 2e-291, 778.7769881775296),
        (1000.0, 5e-324, 218.26424714135766),
        (400.0, 3e-318, 25.4551226130699),
        (0.9, 1e-280, 7.414417701835e-312),
        (1.0, 1e-308, 1e-308),
    ] {
        close(gammaincinv(a, p), z, 1e-13);
        close(chi2_ppf(p, 2.0 * a), 2.0 * z, 1e-13);
    }
}

/// Arguments at the ends of their ranges, and outside.
#[test]
fn arguments_at_the_limits() {
    for (a, x, lower, upper) in [
        (0.0, 1.0, 1.0, 0.0),
        (INF, 1.0, 0.0, 1.0),
        (2.0, 0.0, 0.0, 1.0),
        (2.0, INF, 1.0, 0.0),
    ] {
        assert_eq!((gammainc(a, x), gammaincc(a, x)), (lower, upper), "{a} {x}");
    }
    for (a, x) in [
        (0.0, 0.0),
        (INF, INF),
        (-1.0, 1.0),
        (1.0, -1.0),
        (NAN, 1.0),
        (1.0, NAN),
    ] {
        assert!(
            gammainc(a, x).is_nan() && gammaincc(a, x).is_nan(),
            "{a} {x}"
        );
    }
    for a in [0.0, -1.0, INF, NAN] {
        assert!(standard_density(a, 1.0).is_nan(), "{a}");
        assert!(standard_quantile(a, 0.5, 0.5).is_nan(), "{a}");
        assert!(regularized_gamma(a, 1.0).0.is_nan(), "{a}");
        for p in [0.0, 0.5, 1.0] {
            assert!(gammaincinv(a, p).is_nan() && gammainccinv(a, p).is_nan());
        }
    }
    let densities = [0.5, 1.0, 1.5].map(|a| standard_density(a, 0.0));
    assert_eq!(densities, [INF, 1.0, 0.0]);
    assert_eq!([-1.0, INF].map(|z| standard_density(2.0, z)), [0.0, 0.0]);
    assert!(standard_density(2.0, NAN).is_nan());
    for p in [-0.1, 1.1, NAN] {
        assert!(gammaincinv(2.0, p).is_nan() && gammainccinv(2.0, p).is_nan());
        assert!(chi2_ppf(p, 4.0).is_nan() && chi2_isf(p, 4.0).is_nan());
    }
    assert_eq!([0.0, 1.0].map(|p| gammaincinv(2.0, p)), [0.0, INF]);
    assert_eq!([0.0, 1.0].map(|q| gammainccinv(2.0, q)), [INF, 0.0]);
    assert!(standard_quantile(2.0, NAN, 0.5).is_nan());
    assert!(standard_quantile(2.0, 0.5, NAN).is_nan());
    for (x, df) in [(NAN, 2.0), (1.0, NAN), (1.0, 0.0), (1.0, -2.0)] {
        assert!(chi2_cdf(x, df).is_nan() && chi2_sf(x, df).is_nan());
        assert!(chi2_ppf(x, df).is_nan() && chi2_isf(x, df).is_nan());
    }
    for x in [0.0, -1.0] {
        assert_eq!((chi2_cdf(x, 3.0), chi2_sf(x, 3.0)), (0.0, 1.0));
    }
}
