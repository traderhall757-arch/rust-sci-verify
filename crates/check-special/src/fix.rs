//! The fix in `fixes/special/` (`special_fix`) on the same data as special.

use harness::{Check, FunctionResult, Outcome, finish};
use special_fix::{Beta, Gamma, LambertW as _};

/// I_x(a, b), with `ln_beta` precomputed as the documentation asks.
pub(crate) fn inc_beta(a: f64, b: f64, x: f64) -> f64 {
    x.inc_beta(a, b, a.ln_beta(b))
}

/// The x with I_x(a, b) = p, with `ln_beta` precomputed in the same way.
pub(crate) fn inv_inc_beta(a: f64, b: f64, p: f64) -> f64 {
    p.inv_inc_beta(a, b, a.ln_beta(b))
}

/// P(a, x).
pub(crate) fn inc_gamma(a: f64, x: f64) -> f64 {
    x.inc_gamma(a)
}

/// The largest error of a result.
fn worst(result: &FunctionResult) -> f64 {
    result.points.iter().map(|p| p.error).fold(0.0, f64::max)
}

/// Every point passes, and no error is above the bound of its result, which is far below the
/// tolerances of the datasets. `gamma` and `ln_gamma`, which the patch does not change, have no bound
/// of their own.
#[test]
fn special_fix_matches_reference() {
    let results = [
        Check {
            function: "special_fix::Beta::inc_beta",
            dataset: "betainc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(inc_beta(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "special_fix::Beta::inc_beta",
            dataset: "betainc_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(inc_beta(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "special_fix::Beta::inc_beta",
            dataset: "betainc_switch",
            expected: &[],
        }
        .run(|p| Outcome::scalar(inc_beta(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "special_fix::Beta::inv_inc_beta",
            dataset: "betaincinv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(inv_inc_beta(p.scalar("a"), p.scalar("b"), p.scalar("p")))),
        Check {
            function: "special_fix::Beta::ln_beta",
            dataset: "betaln",
            expected: &[],
        }
        .run(|p| Outcome::scalar(p.scalar("a").ln_beta(p.scalar("b")))),
        Check {
            function: "special_fix::Gamma::inc_gamma",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(inc_gamma(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "special_fix::Gamma::inc_gamma",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(inc_gamma(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "special_fix::Gamma::inc_gamma",
            dataset: "gammainc_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(inc_gamma(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "special_fix::Gamma::digamma",
            dataset: "digamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Gamma::digamma(p.scalar("x")))),
        Check {
            function: "special_fix::Gamma::trigamma",
            dataset: "trigamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Gamma::trigamma(&p.scalar("x")))),
        Check {
            function: "special_fix::Gamma::gamma",
            dataset: "gamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Gamma::gamma(p.scalar("x")))),
        Check {
            function: "special_fix::Gamma::ln_gamma",
            dataset: "gammaln",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Gamma::ln_gamma(p.scalar("x")).0)),
        Check {
            function: "special_fix::LambertW::lambert_w0",
            dataset: "lambertw0",
            expected: &[],
        }
        .run(|p| Outcome::scalar(p.scalar("x").lambert_w0())),
        Check {
            function: "special_fix::LambertW::lambert_wm1",
            dataset: "lambertwm1",
            expected: &[],
        }
        .run(|p| Outcome::scalar(p.scalar("x").lambert_wm1())),
    ];
    finish("special-fix", &results);
    let bounds = [
        3e-13,
        6e-13,
        4e-14,
        2e-13,
        2e-13,
        2e-13,
        3e-13,
        2e-13,
        1.0,
        1.0,
        f64::INFINITY,
        f64::INFINITY,
        1.0,
        1.0,
    ];
    for (result, bound) in results.iter().zip(bounds) {
        let error = worst(result);
        println!(
            "{} {}: {error:e}",
            result.check.function, result.check.dataset
        );
        assert!(
            error <= bound,
            "{} on {}: {error:e}",
            result.check.function,
            result.check.dataset
        );
    }
}
