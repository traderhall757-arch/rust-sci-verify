//! `scirs2_core_fix` where the datasets do not look: the changes from one method to another, the functions of the
//! chi-square distribution, the smallest probabilities, and the errors. The values are mpmath's, at 60 digits.

use scirs2_core_fix::numeric::gammainc::{
    chi2_isf, chi2_ppf, gammainccinv, gammaincinv, standard_quantile,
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
    for a in [0.0, -1.0, INF, NAN] {
        assert!(standard_quantile(a, 0.5, 0.5).is_nan(), "{a}");
        for p in [0.0, 0.5, 1.0] {
            assert!(gammaincinv(a, p).is_nan() && gammainccinv(a, p).is_nan());
        }
    }
    for p in [-0.1, 1.1, NAN] {
        assert!(gammaincinv(2.0, p).is_nan() && gammainccinv(2.0, p).is_nan());
        assert!(chi2_ppf(p, 4.0).is_nan() && chi2_isf(p, 4.0).is_nan());
    }
    assert_eq!([0.0, 1.0].map(|p| gammaincinv(2.0, p)), [0.0, INF]);
    assert_eq!([0.0, 1.0].map(|q| gammainccinv(2.0, q)), [INF, 0.0]);
    assert!(standard_quantile(2.0, NAN, 0.5).is_nan());
    assert!(standard_quantile(2.0, 0.5, NAN).is_nan());
    for (p, df) in [(NAN, 2.0), (0.5, NAN), (0.5, 0.0), (0.5, -2.0)] {
        assert!(chi2_ppf(p, df).is_nan() && chi2_isf(p, df).is_nan());
    }
}
