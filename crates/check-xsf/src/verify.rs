use harness::{Check, Dataset, Expected, Outcome, Point, Tag, finish, workspace_root};

use crate::expected;

/// The points of the gammaln dataset where xsf's real `loggamma` is defined:
/// x > 0, and the poles. Like SciPy's `loggamma`, xsf's real function returns
/// NaN for x < 0 by design (log Gamma is complex there; the complex
/// `loggamma` gives the principal branch), so the points with x < 0 that are
/// not poles are not run. The report counts only these points, and its grid
/// line says so.
fn loggamma_domain() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "gammaln").unwrap_or_else(|e| panic!("gammaln: {e}"));
    data.points
        .retain(|p| p.scalar("x") > 0.0 || p.tags.contains(&Tag::Pole));
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the gammaln grid with x > 0 or a pole, {} of its points (xsf's real \
         loggamma is NaN for x < 0 by design, as SciPy's). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// J_nu(x) through the real-order function on real arguments.
fn bessel_j(p: &Point) -> Outcome {
    Outcome::scalar(xsf::bessel_j(p.scalar("nu"), p.scalar("x")))
}

/// I_nu(x) through the real-order function on real arguments.
fn bessel_i(p: &Point) -> Outcome {
    Outcome::scalar(xsf::bessel_i(p.scalar("nu"), p.scalar("x")))
}

/// S(x), the first of the pair xsf's real `fresnel` returns.
fn fresnel_s(p: &Point) -> Outcome {
    Outcome::scalar(xsf::fresnel(p.scalar("x")).0)
}

/// C(x), the second of the pair.
fn fresnel_c(p: &Point) -> Outcome {
    Outcome::scalar(xsf::fresnel(p.scalar("x")).1)
}

#[test]
fn xsf_matches_reference() {
    let results = [
        Check {
            function: "xsf::bessel_j",
            dataset: "jv",
            expected: &[],
        }
        .run(bessel_j),
        Check {
            function: "xsf::bessel_j",
            dataset: "jv_large",
            expected: &[],
        }
        .run(bessel_j),
        Check {
            function: "xsf::bessel_i",
            dataset: "iv",
            expected: &[],
        }
        .run(bessel_i),
        Check {
            function: "xsf::bessel_i",
            dataset: "iv_large",
            expected: &[],
        }
        .run(bessel_i),
        Check {
            function: "xsf::bessel_i",
            dataset: "iv_nonint",
            expected: &[],
        }
        .run(bessel_i),
        Check {
            function: "xsf::bessel_k0",
            dataset: "k0",
            expected: &[Expected {
                finding: "147-xsf-bessel_k0",
                points: expected::BESSEL_K0,
            }],
        }
        .run(|p| Outcome::scalar(xsf::bessel_k0(p.scalar("x")))),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_s",
            expected: &[],
        }
        .run(fresnel_s),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_s_large",
            expected: &[],
        }
        .run(fresnel_s),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_c",
            expected: &[],
        }
        .run(fresnel_c),
        Check {
            function: "xsf::fresnel",
            dataset: "fresnel_c_large",
            expected: &[],
        }
        .run(fresnel_c),
        Check {
            function: "xsf::binom",
            dataset: "binom",
            expected: &[Expected {
                finding: "087-xsf-binom",
                points: expected::BINOM,
            }],
        }
        .run(|p| Outcome::scalar(xsf::binom(p.scalar("n"), p.scalar("k")))),
        Check {
            function: "xsf::loggamma",
            dataset: "gammaln",
            expected: &[],
        }
        .run_on(loggamma_domain(), |p| {
            Outcome::scalar(xsf::loggamma(p.scalar("x")))
        }),
    ];
    finish("xsf", &results);
}
