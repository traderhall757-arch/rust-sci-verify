use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use num_complex::Complex64;

use crate::expected;

/// A `SpecialResult` as an outcome: the value, or the error's message.
fn outcome(r: scirs2_special::SpecialResult<f64>) -> Outcome {
    match r {
        Ok(y) => Outcome::scalar(y),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The transformation of every value, or the first error.
fn boxcox(p: &Point) -> Outcome {
    let t = |y: &f64| scirs2_special::boxcox(*y, p.scalar("lmbda"));
    match p.inputs["y"].iter().map(t).collect() {
        Ok(t) => Outcome::Value(vec![t]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A whole-number input as the crate's `u32` argument.
fn whole(p: &Point, name: &str) -> u32 {
    let v = p.scalar(name);
    assert!(
        v.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(&v),
        "{name} = {v} is not a u32"
    );
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "v is a whole number in the u32 range (asserted above)"
    )]
    let v = v as u32;
    v
}

/// The points of a dataset whose `names` inputs are all whole numbers from 0
/// to `u32::MAX`, the arguments the crate's integer functions take. The
/// report counts only these points, and its grid line says so.
fn u32_points(dataset: &str, names: &[&str]) -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), dataset).unwrap_or_else(|e| panic!("{dataset}: {e}"));
    let fits = |v: f64| v.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(&v);
    data.points
        .retain(|p| names.iter().all(|n| fits(p.scalar(n))));
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the {dataset} grid with whole {} from 0 to 2^32 - 1, {} of its points \
         (the crate takes u32 arguments). The full grid: {}",
        names.join(" and "),
        data.points.len(),
        data.header.grid
    );
    data
}

/// The argument z = x + iy of a complex function.
fn argument(p: &Point) -> Complex64 {
    Complex64::new(p.scalar("x"), p.scalar("y"))
}

/// One complex result, judged by its modulus.
fn complex(w: Complex64) -> Outcome {
    Outcome::Value(vec![vec![w.re, w.im]])
}

/// The stopping tolerance that `lambert_w`'s documentation calls its default,
/// SciPy's too.
const LAMBERT_W_TOL: f64 = 1e-8;

/// W_k(x + iy) on the dataset's branch k = -1, 0 or 1.
fn lambert_w(p: &Point) -> scirs2_special::SpecialResult<Complex64> {
    let k = p.scalar("k");
    let k = [-1, 0, 1]
        .into_iter()
        .find(|b| f64::from(*b).to_bits() == k.to_bits());
    scirs2_special::lambert_w(argument(p), k.expect("a branch -1, 0 or 1"), LAMBERT_W_TOL)
}

fn fresnel_s(p: &Point) -> Outcome {
    outcome(scirs2_special::fresnels(p.scalar("x")))
}

fn fresnel_c(p: &Point) -> Outcome {
    outcome(scirs2_special::fresnelc(p.scalar("x")))
}

#[test]
fn scirs2_special_matches_reference() {
    let results = [
        Check {
            function: "scirs2_special::fresnels",
            dataset: "fresnel_s",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELS,
            }],
        }
        .run(fresnel_s),
        Check {
            function: "scirs2_special::fresnels",
            dataset: "fresnel_s_large",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELS_LARGE,
            }],
        }
        .run(fresnel_s),
        Check {
            function: "scirs2_special::fresnelc",
            dataset: "fresnel_c",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELC,
            }],
        }
        .run(fresnel_c),
        Check {
            function: "scirs2_special::fresnelc",
            dataset: "fresnel_c_large",
            expected: &[Expected {
                finding: "148-scirs2-special-fresnel",
                points: expected::FRESNELC_LARGE,
            }],
        }
        .run(fresnel_c),
        Check {
            function: "scirs2_special::erf",
            dataset: "erf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::erf(p.scalar("x")))),
        Check {
            function: "scirs2_special::erfc",
            dataset: "erfc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::erfc(p.scalar("x")))),
        Check {
            function: "scirs2_special::erfcx",
            dataset: "erfcx",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::erfcx(p.scalar("x")))),
        Check {
            function: "scirs2_special::erfinv",
            dataset: "erfinv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::erfinv(p.scalar("p")))),
        Check {
            function: "scirs2_special::dawsn",
            dataset: "dawson",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::dawsn(p.scalar("x")))),
        Check {
            function: "scirs2_special::j0",
            dataset: "j0",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::j0(p.scalar("x")))),
        Check {
            function: "scirs2_special::j0",
            dataset: "j0_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::j0(p.scalar("x")))),
        Check {
            function: "scirs2_special::j1",
            dataset: "j1",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::j1(p.scalar("x")))),
        Check {
            function: "scirs2_special::j1",
            dataset: "j1_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::j1(p.scalar("x")))),
        Check {
            function: "scirs2_special::jv",
            dataset: "jv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::jv(p.scalar("nu"), p.scalar("x")))),
        Check {
            function: "scirs2_special::jv",
            dataset: "jv_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::jv(p.scalar("nu"), p.scalar("x")))),
        Check {
            function: "scirs2_special::gamma",
            dataset: "gamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::gamma(p.scalar("x")))),
        Check {
            function: "scirs2_special::gammaln",
            dataset: "gammaln",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::gammaln(p.scalar("x")))),
        Check {
            function: "scirs2_special::gammasgn",
            dataset: "gammasgn",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::gammasgn(p.scalar("x")))),
        Check {
            function: "scirs2_special::digamma",
            dataset: "digamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::digamma(p.scalar("x")))),
        Check {
            function: "scirs2_special::polygamma",
            dataset: "trigamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::polygamma(1, p.scalar("x")))),
        Check {
            function: "scirs2_special::polygamma",
            dataset: "polygamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::polygamma(whole(p, "n"), p.scalar("x")))),
        Check {
            function: "scirs2_special::gammainc",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| outcome(scirs2_special::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_special::gammainc",
            dataset: "gammainc_large",
            expected: &[],
        }
        .run(|p| outcome(scirs2_special::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_special::gammainc",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| outcome(scirs2_special::gammainc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_special::gammaincc",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| outcome(scirs2_special::gammaincc(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "scirs2_special::ndtr",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::ndtr(p.scalar("x")))),
        Check {
            function: "scirs2_special::ndtri",
            dataset: "norm_ppf",
            expected: &[],
        }
        .run(|p| outcome(scirs2_special::ndtri(p.scalar("p")))),
        Check {
            function: "scirs2_special::entr",
            dataset: "entr",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::entr(p.scalar("x")))),
        Check {
            function: "scirs2_special::xlogy",
            dataset: "xlogy",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::xlogy(p.scalar("x"), p.scalar("y")))),
        Check {
            function: "scirs2_special::factorial",
            dataset: "factorial",
            expected: &[],
        }
        .run_on(u32_points("factorial", &["n"]), |p| {
            outcome(scirs2_special::factorial(whole(p, "n")))
        }),
        Check {
            function: "scirs2_special::binomial",
            dataset: "binom",
            expected: &[],
        }
        .run_on(u32_points("binom", &["n", "k"]), |p| {
            outcome(scirs2_special::binomial(whole(p, "n"), whole(p, "k")))
        }),
        Check {
            function: "scirs2_special::beta",
            dataset: "beta",
            expected: &[Expected {
                finding: "161-scirs2-special-beta-overflow",
                points: expected::BETA,
            }],
        }
        .run(|p| Outcome::scalar(scirs2_special::beta(p.scalar("a"), p.scalar("b")))),
        Check {
            function: "scirs2_special::betaln",
            dataset: "betaln",
            expected: &[Expected {
                finding: "161-scirs2-special-beta-overflow",
                points: expected::BETA,
            }],
        }
        .run(|p| Outcome::scalar(scirs2_special::betaln(p.scalar("a"), p.scalar("b")))),
        Check {
            function: "scirs2_special::hyp2f1",
            dataset: "hyp2f1",
            expected: &[Expected {
                finding: "154-scirs2-special-hyp2f1",
                points: expected::HYP2F1,
            }],
        }
        .run(|p| {
            outcome(scirs2_special::hyp2f1(
                p.scalar("a"),
                p.scalar("b"),
                p.scalar("c"),
                p.scalar("z"),
            ))
        }),
        Check {
            function: "scirs2_special::expit",
            dataset: "expit",
            expected: &[Expected {
                finding: "155-scirs2-special-expit",
                points: expected::EXPIT,
            }],
        }
        .run(|p| Outcome::scalar(scirs2_special::expit(p.scalar("x")))),
        Check {
            function: "scirs2_special::logit",
            dataset: "logit",
            expected: &[Expected {
                finding: "156-scirs2-special-logit",
                points: expected::LOGIT,
            }],
        }
        .run(|p| outcome(scirs2_special::logit(p.scalar("p")))),
        Check {
            function: "scirs2_special::boxcox, value by value",
            dataset: "boxcox",
            expected: &[Expected {
                finding: "238-scirs2-special-boxcox",
                points: expected::BOXCOX,
            }],
        }
        .run(boxcox),
        Check {
            function: "scirs2_special::inv_boxcox",
            dataset: "inv_boxcox",
            expected: &[Expected {
                finding: "157-scirs2-special-inv-boxcox",
                points: expected::INV_BOXCOX,
            }],
        }
        .run(|p| outcome(scirs2_special::inv_boxcox(p.scalar("y"), p.scalar("lmbda")))),
        Check {
            function: "scirs2_special::k0",
            dataset: "k0",
            expected: &[Expected {
                finding: "158-scirs2-special-k0",
                points: expected::K0,
            }],
        }
        .run(|p| Outcome::scalar(scirs2_special::k0(p.scalar("x")))),
        Check {
            function: "scirs2_special::logsumexp",
            dataset: "logsumexp",
            expected: &[Expected {
                finding: "159-scirs2-special-logsumexp",
                points: expected::LOGSUMEXP,
            }],
        }
        .run(|p| outcome(scirs2_special::logsumexp(p.inputs["x"].as_slice().into()))),
        Check {
            function: "scirs2_special::ellipk",
            dataset: "ellipk",
            expected: &[Expected {
                finding: "160-scirs2-special-ellipk",
                points: expected::ELLIPK,
            }],
        }
        .run(|p| Outcome::scalar(scirs2_special::ellipk(p.scalar("m")))),
        Check {
            function: "scirs2_special::gammainccinv",
            dataset: "gamma_isf",
            expected: &[Expected {
                finding: "202-scirs2-special-gammainccinv-subnormal",
                points: expected::GAMMAINCCINV,
            }],
        }
        .run(|p| outcome(scirs2_special::gammainccinv(p.scalar("a"), p.scalar("q")))),
        Check {
            function: "scirs2_special::faddeeva_complex",
            dataset: "faddeeva",
            expected: &[Expected {
                finding: "266-scirs2-special-faddeeva_complex",
                points: expected::FADDEEVA_COMPLEX,
            }],
        }
        .run(|p| {
            let w = scirs2_special::faddeeva_complex(argument(p));
            Outcome::Value(vec![vec![w.re], vec![w.im]])
        }),
        Check {
            function: "scirs2_special::faddeeva_complex",
            dataset: "faddeeva_lower",
            expected: &[Expected {
                finding: "266-scirs2-special-faddeeva_complex",
                points: expected::FADDEEVA_COMPLEX_LOWER,
            }],
        }
        .run(|p| complex(scirs2_special::faddeeva_complex(argument(p)))),
        Check {
            function: "scirs2_special::loggamma_complex",
            dataset: "loggamma_complex",
            expected: &[Expected {
                finding: "267-scirs2-special-loggamma_complex",
                points: expected::LOGGAMMA_COMPLEX,
            }],
        }
        .run(|p| complex(scirs2_special::loggamma_complex(argument(p)))),
        Check {
            function: "scirs2_special::lambert_w",
            dataset: "lambertw",
            expected: &[Expected {
                finding: "265-scirs2-special-lambert_w",
                points: expected::LAMBERT_W,
            }],
        }
        .run(|p| match lambert_w(p) {
            Ok(w) => Outcome::Value(vec![vec![w.re], vec![w.im]]),
            Err(e) => Outcome::Error(e.to_string()),
        }),
        Check {
            function: "scirs2_special::lambert_w",
            dataset: "lambertw_near",
            expected: &[Expected {
                finding: "265-scirs2-special-lambert_w",
                points: expected::LAMBERT_W_NEAR,
            }],
        }
        .run(|p| match lambert_w(p) {
            Ok(w) => complex(w),
            Err(e) => Outcome::Error(e.to_string()),
        }),
        Check {
            function: "scirs2_special::lambert_w_real",
            dataset: "lambertw0",
            expected: &[Expected {
                finding: "265-scirs2-special-lambert_w",
                points: expected::LAMBERT_W_REAL,
            }],
        }
        .run(|p| outcome(scirs2_special::lambert_w_real(p.scalar("x"), LAMBERT_W_TOL))),
        Check {
            function: "scirs2_special::polygamma",
            dataset: "polygamma_negative",
            expected: &[],
        }
        .run(|p| Outcome::scalar(scirs2_special::polygamma(whole(p, "n"), p.scalar("x")))),
        Check {
            function: "scirs2_special::logsumexp",
            dataset: "logsumexp_near_zero",
            expected: &[],
        }
        .run(
            |p| match scirs2_special::logsumexp(p.inputs["x"].as_slice().into()) {
                Ok(y) => Outcome::Value(vec![vec![y]]),
                Err(e) => Outcome::Error(e.to_string()),
            },
        ),
    ];
    finish("scirs2-special", &results);
}
