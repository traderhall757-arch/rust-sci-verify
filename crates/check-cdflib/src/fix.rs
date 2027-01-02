//! The fix in `fixes/cdflib/` (`cdflib_fix`) on the same data as cdflib.

use harness::{Check, FunctionResult, finish};

use crate::calls::fix;

/// The largest error of a result.
fn worst(result: &FunctionResult) -> f64 {
    result.points.iter().map(|p| p.error).fold(0.0, f64::max)
}

/// Every point passes, and no error is above the bound of its result, which is far below the
/// tolerances of the datasets.
#[test]
fn cdflib_fix_matches_reference() {
    let results = [
        // The constructors, by way of one.
        Check {
            function: "cdflib_fix::Gamma::new",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(fix::gamma_ccdf),
        Check {
            function: "cdflib_fix::FisherSnedecor::inverse_ccdf",
            dataset: "f_isf",
            expected: &[],
        }
        .run(fix::f_upper_quantile),
        Check {
            function: "cdflib_fix::ChiSquared::inverse_ccdf",
            dataset: "chi2_isf",
            expected: &[],
        }
        .run(fix::chi2_upper_quantile),
        Check {
            function: "cdflib_fix::Beta::inverse_ccdf",
            dataset: "beta_isf",
            expected: &[],
        }
        .run(fix::beta_upper_quantile),
        Check {
            function: "cdflib_fix::Binomial::inverse_ccdf, rounded up",
            dataset: "binom_isf",
            expected: &[],
        }
        .run(fix::binomial_upper_quantile),
        Check {
            function: "cdflib_fix::Gamma::inverse_ccdf",
            dataset: "gamma_isf",
            expected: &[],
        }
        .run(fix::gamma_upper_quantile),
        Check {
            function: "cdflib_fix::Normal::cdf",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(fix::normal_cdf),
        Check {
            function: "cdflib_fix::StudentsT::cdf",
            dataset: "t_cdf",
            expected: &[],
        }
        .run(fix::t_cdf),
        Check {
            function: "cdflib_fix::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(fix::gamma_cdf),
        Check {
            function: "cdflib_fix::ChiSquared::cdf (at 2a and 2x)",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(fix::chi2_cdf),
        Check {
            function: "cdflib_fix::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[],
        }
        .run(fix::beta_cdf),
        Check {
            function: "cdflib_fix::FisherSnedecor::cdf",
            dataset: "f_cdf",
            expected: &[],
        }
        .run(fix::f_cdf),
        Check {
            function: "cdflib_fix::Binomial::cdf",
            dataset: "binom_cdf",
            expected: &[],
        }
        .run(fix::binomial_cdf),
        Check {
            function: "cdflib_fix::Normal::ccdf",
            dataset: "norm_sf",
            expected: &[],
        }
        .run(fix::normal_ccdf),
        Check {
            function: "cdflib_fix::StudentsT::ccdf",
            dataset: "t_sf",
            expected: &[],
        }
        .run(fix::t_ccdf),
        Check {
            function: "cdflib_fix::Gamma::ccdf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(fix::gamma_ccdf),
        Check {
            function: "cdflib_fix::ChiSquared::ccdf (at 2a and 2x)",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(fix::chi2_ccdf),
        Check {
            function: "cdflib_fix::Beta::ccdf",
            dataset: "beta_sf",
            expected: &[],
        }
        .run(fix::beta_ccdf),
        Check {
            function: "cdflib_fix::FisherSnedecor::ccdf",
            dataset: "f_sf",
            expected: &[],
        }
        .run(fix::f_ccdf),
        Check {
            function: "cdflib_fix::Binomial::ccdf",
            dataset: "binom_sf",
            expected: &[],
        }
        .run(fix::binomial_ccdf),
        Check {
            function: "cdflib_fix::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[],
        }
        .run(fix::gamma_pdf),
        Check {
            function: "cdflib_fix::ChiSquared::pdf",
            dataset: "chi2_pdf",
            expected: &[],
        }
        .run(fix::chi2_pdf),
        Check {
            function: "cdflib_fix::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[],
        }
        .run(fix::beta_pdf),
        Check {
            function: "cdflib_fix::Binomial::pmf",
            dataset: "binom_pmf",
            expected: &[],
        }
        .run(fix::binomial_pmf),
        Check {
            function: "cdflib_fix::Binomial::ln_pmf",
            dataset: "binom_logpmf",
            expected: &[],
        }
        .run(fix::binomial_ln_pmf),
        Check {
            function: "cdflib_fix::Normal::inverse_ccdf",
            dataset: "norm_isf",
            expected: &[],
        }
        .run(fix::normal_upper_quantile),
        Check {
            function: "cdflib_fix::StudentsT::inverse_ccdf",
            dataset: "t_isf",
            expected: &[],
        }
        .run(fix::t_upper_quantile),
        Check {
            function: "cdflib_fix::FisherSnedecor::inverse_cdf",
            dataset: "f_ppf",
            expected: &[],
        }
        .run(fix::f_quantile),
        Check {
            function: "cdflib_fix::Beta::inverse_cdf",
            dataset: "betaincinv",
            expected: &[],
        }
        .run(fix::beta_quantile),
        Check {
            function: "cdflib_fix::ChiSquared::inverse_cdf (at 2a, halved)",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(fix::chi2_quantile),
        Check {
            function: "cdflib_fix::Gamma::inverse_cdf",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(fix::gamma_quantile),
        Check {
            function: "cdflib_fix::StudentsT::inverse_cdf",
            dataset: "t_ppf",
            expected: &[],
        }
        .run(fix::t_quantile),
        Check {
            function: "cdflib_fix::Normal::inverse_cdf",
            dataset: "norm_ppf",
            expected: &[],
        }
        .run(fix::normal_quantile),
    ];
    finish("cdflib-fix", &results);
    // The largest error of each check, with a little room.
    let bounds = [
        5.5e-14, 1.6e-13, 4.1e-14, 6.3e-14, 0.0, 4.1e-14, 5.4e-16, 1.1e-13, 1.2e-13, 1.2e-13,
        5.6e-14, 1.4e-13, 5.7e-14, 5.4e-16, 1.1e-13, 5.5e-14, 5.5e-14, 1.2e-13, 4.2e-13, 6.4e-14,
        1.0e-13, 1.3e-13, 1.1e-13, 9.2e-14, 1.1e-15, 8.1e-16, 8.6e-14, 1.6e-13, 5.7e-14, 3.9e-14,
        3.9e-14, 8.6e-14, 8.1e-16,
    ];
    assert_eq!(results.len(), bounds.len());
    for (result, bound) in results.iter().zip(bounds) {
        let (error, call) = (worst(result), &result.check);
        println!("{} on {}: {error:e}", call.function, call.dataset);
        assert!(error <= bound, "{}: {error:e}", call.function);
    }
}
