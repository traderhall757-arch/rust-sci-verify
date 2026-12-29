//! The fixes in `fixes/scirs2-special/` (`scirs2_special_fix`) and `fixes/scirs2-core/`
//! (`scirs2_core_fix`) on the same data as scirs2-special.

use harness::{Check, FunctionResult, Outcome, Point, finish};
use scirs2_core_fix::numeric::gammainc;

use crate::calls::{outcome, patched};

/// The largest error of a result.
fn worst(result: &FunctionResult) -> f64 {
    result.points.iter().map(|p| p.error).fold(0.0, f64::max)
}

/// Writes the report, and asserts that every point passes and that no error is above the bound of its result, which is far
/// below the tolerances of the datasets.
fn check(name: &str, results: &[FunctionResult], bounds: &[f64]) {
    finish(name, results);
    assert_eq!(results.len(), bounds.len());
    for (result, &bound) in results.iter().zip(bounds) {
        let (error, call) = (worst(result), &result.check);
        println!("{} on {}: {error:e}", call.function, call.dataset);
        assert!(error <= bound, "{}: {error:e}", call.function);
    }
}

#[test]
fn scirs2_special_fix_matches_reference() {
    let results = [
        Check {
            function: "scirs2_special_fix::fresnels",
            dataset: "fresnel_s",
            expected: &[],
        }
        .run(patched::fresnel_s),
        Check {
            function: "scirs2_special_fix::fresnels",
            dataset: "fresnel_s_large",
            expected: &[],
        }
        .run(patched::fresnel_s),
        Check {
            function: "scirs2_special_fix::fresnelc",
            dataset: "fresnel_c",
            expected: &[],
        }
        .run(patched::fresnel_c),
        Check {
            function: "scirs2_special_fix::fresnelc",
            dataset: "fresnel_c_large",
            expected: &[],
        }
        .run(patched::fresnel_c),
        Check {
            function: "scirs2_special_fix::fresnel",
            dataset: "fresnel_c",
            expected: &[],
        }
        .run(|p| outcome(scirs2_special_fix::fresnel(p.scalar("x")).map(|(_, c)| c))),
        Check {
            function: "scirs2_special_fix::beta",
            dataset: "beta",
            expected: &[],
        }
        .run(patched::beta),
        Check {
            function: "scirs2_special_fix::betaln",
            dataset: "betaln",
            expected: &[],
        }
        .run(patched::betaln),
        Check {
            function: "scirs2_special_fix::hyp2f1",
            dataset: "hyp2f1",
            expected: &[],
        }
        .run(patched::hyp2f1),
        Check {
            function: "scirs2_special_fix::expit",
            dataset: "expit",
            expected: &[],
        }
        .run(patched::expit),
        Check {
            function: "scirs2_special_fix::logit",
            dataset: "logit",
            expected: &[],
        }
        .run(patched::logit),
        Check {
            function: "scirs2_special_fix::boxcox",
            dataset: "boxcox",
            expected: &[],
        }
        .run(patched::boxcox),
        Check {
            function: "scirs2_special_fix::inv_boxcox",
            dataset: "inv_boxcox",
            expected: &[],
        }
        .run(patched::inv_boxcox),
        Check {
            function: "scirs2_special_fix::k0",
            dataset: "k0",
            expected: &[],
        }
        .run(patched::k0),
        Check {
            function: "scirs2_special_fix::logsumexp",
            dataset: "logsumexp",
            expected: &[],
        }
        .run(patched::logsumexp),
        Check {
            function: "scirs2_special_fix::logsumexp",
            dataset: "logsumexp_near_zero",
            expected: &[],
        }
        .run(patched::logsumexp),
        Check {
            function: "scirs2_special_fix::ellipk",
            dataset: "ellipk",
            expected: &[],
        }
        .run(patched::ellipk),
        Check {
            function: "scirs2_special_fix::elliptic_k",
            dataset: "ellipk",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special_fix::elliptic_k(p.scalar("m")))),
        Check {
            function: "scirs2_special_fix::faddeeva_complex",
            dataset: "faddeeva",
            expected: &[],
        }
        .run(patched::faddeeva),
        Check {
            function: "scirs2_special_fix::faddeeva_complex",
            dataset: "faddeeva_lower",
            expected: &[],
        }
        .run(patched::faddeeva_lower),
        Check {
            function: "scirs2_special_fix::loggamma_complex",
            dataset: "loggamma_complex",
            expected: &[],
        }
        .run(patched::loggamma),
        Check {
            function: "scirs2_special_fix::lambert_w",
            dataset: "lambertw",
            expected: &[],
        }
        .run(patched::lambert_w),
        Check {
            function: "scirs2_special_fix::lambert_w",
            dataset: "lambertw_near",
            expected: &[],
        }
        .run(patched::lambert_w_near),
        Check {
            function: "scirs2_special_fix::lambert_w_real",
            dataset: "lambertw0",
            expected: &[],
        }
        .run(patched::lambert_w_real),
    ];
    // In the order of the results
    let bounds = [
        3e-16, 0.0, 5e-16, 3e-16, 5e-16, 2e-15, 2e-14, 2e-16, 3e-16, 4e-16, 5e-16, 1e-14, 7e-16,
        5e-15, 2e-16, 1e-15, 1e-15, 6e-15, 1e-14, 5e-14, 5e-16, 1e-15, 2e-15,
    ];
    check("scirs2-special-fix", &results, &bounds);
}

/// The gamma density from z^a e^-z / Gamma(a), of which it is the z-th part, but at z = 0 and where
/// that product is no normal number.
fn density(p: &Point, prefix: impl Fn(f64, f64) -> f64) -> f64 {
    let (a, x) = (p.scalar("a"), p.scalar("x"));
    let product = prefix(a, x);
    if x > 0.0 && product.is_normal() {
        product / x
    } else {
        gammainc::standard_density(a, x)
    }
}

/// scirs2-special's incomplete gamma functions are scirs2-core's.
#[test]
fn scirs2_core_fix_matches_reference() {
    let results = [
        Check {
            function: "scirs2_core_fix::numeric::gammainc::gammainc",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::gammainc",
            dataset: "gammainc_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::gammainc",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::gammaincc",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::gammaincc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::standard_density",
            dataset: "gamma_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::standard_density(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::gammaincinv",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::gammaincinv(p.scalar("a"), p.scalar("p")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::gammainccinv",
            dataset: "gamma_isf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::gammainccinv(p.scalar("a"), p.scalar("q")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::regularized_gamma",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::regularized_gamma(p.scalar("a"), p.scalar("x")).0)),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::standard_quantile",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| {
            Outcome::scalar(gammainc::standard_quantile(
                p.scalar("a"),
                p.scalar("p"),
                1.0 - p.scalar("p"),
            ))
        }),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::gamma_prefix",
            dataset: "gamma_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(density(p, gammainc::gamma_prefix))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::ln_gamma_prefix",
            dataset: "gamma_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(density(p, |a, x| gammainc::ln_gamma_prefix(a, x).exp()))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::chi2_cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::chi2_cdf(2.0 * p.scalar("x"), 2.0 * p.scalar("a")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::chi2_sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::chi2_sf(2.0 * p.scalar("x"), 2.0 * p.scalar("a")))),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::chi2_ppf",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::chi2_ppf(p.scalar("p"), 2.0 * p.scalar("a")) / 2.0)),
        Check {
            function: "scirs2_core_fix::numeric::gammainc::chi2_isf",
            dataset: "gamma_isf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(gammainc::chi2_isf(p.scalar("q"), 2.0 * p.scalar("a")) / 2.0)),
    ];
    let bounds = [
        2e-15, 1e-15, 2e-15, 4e-15, 1e-13, 5e-14, 5e-14, 2e-15, 5e-14, 1e-13, 2e-13, 2e-15, 4e-15,
        5e-14, 5e-14,
    ];
    check("scirs2-core-fix", &results, &bounds);
}
