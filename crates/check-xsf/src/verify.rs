use harness::{Check, Dataset, Expected, Outcome, Point, Tag, finish, workspace_root};

use num_complex::Complex64;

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

/// w(x + iy), the Faddeeva function, as its real and imaginary parts.
fn wofz(p: &Point) -> Outcome {
    let w = xsf::wofz(Complex64::new(p.scalar("x"), p.scalar("y")));
    Outcome::Value(vec![vec![w.re], vec![w.im]])
}

/// psi^(n)(x); the dataset's orders are whole numbers from 2 to 300, exact
/// as doubles, so the conversion to `u32` is exact.
fn polygamma(p: &Point) -> Outcome {
    let n = p.scalar("n");
    assert!(
        n.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(&n),
        "order {n} is not a u32"
    );
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "n is a whole number in the u32 range (asserted above)"
    )]
    let n = n as u32;
    Outcome::scalar(xsf::polygamma(n, p.scalar("x")))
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
            function: "xsf::expit",
            dataset: "expit",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::expit(p.scalar("x")))),
        Check {
            function: "xsf::logit",
            dataset: "logit",
            expected: &[],
        }
        .run(|p| Outcome::scalar(xsf::logit(p.scalar("p")))),
        Check {
            function: "xsf::inv_boxcox",
            dataset: "inv_boxcox",
            expected: &[Expected {
                finding: "134-xsf-inv-boxcox-subnormal-lambda",
                points: expected::INV_BOXCOX,
            }],
        }
        .run(|p| Outcome::scalar(xsf::inv_boxcox(p.scalar("y"), p.scalar("lmbda")))),
        Check {
            function: "xsf::wofz",
            dataset: "faddeeva",
            expected: &[Expected {
                finding: "140-xsf-wofz-huge",
                points: expected::WOFZ,
            }],
        }
        .run(wofz),
        Check {
            function: "xsf::wofz",
            dataset: "faddeeva_huge",
            expected: &[Expected {
                finding: "140-xsf-wofz-huge",
                points: expected::WOFZ_HUGE,
            }],
        }
        .run(wofz),
        Check {
            function: "xsf::polygamma",
            dataset: "polygamma",
            expected: &[
                Expected {
                    finding: "141-xsf-polygamma",
                    points: expected::POLYGAMMA_FACTORIAL,
                },
                Expected {
                    finding: "141-xsf-polygamma",
                    points: expected::POLYGAMMA_ZETA,
                },
            ],
        }
        .run(polygamma),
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
