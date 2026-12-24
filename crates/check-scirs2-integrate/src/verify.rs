use harness::{Check, Expected, Outcome, Point, finish};
use integrands::{Samples, one_variable, two_variables};
use scirs2_core::ndarray::{Array1, arr1};
use scirs2_integrate::cubature::{Bound, CubatureOptions, cubature, nquad};
use scirs2_integrate::quad::QuadOptions;
use scirs2_integrate::quad_vec::{QuadVecOptions, quad_vec};
use scirs2_integrate::tanhsinh::{TanhSinhOptions, tanhsinh};

use crate::expected;

/// The accuracy every call asks for, absolute and relative.
const REQUEST: f64 = 1e-10;

/// The dataset's integrand of one variable.
fn integrand(p: &Point) -> impl Fn(f64) -> f64 + Copy + use<> {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    move |x| one_variable(kind, s, t, x)
}

/// The value of a result, or the crate's error.
fn outcome<R, E: ToString>(result: Result<R, E>, value: impl Fn(&R) -> f64) -> Outcome {
    match result {
        Ok(r) => Outcome::scalar(value(&r)),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.integrate.quad` on the crate's adaptive Simpson `quad`, with
/// `max_evals` 50,000: the default of 500 ends most calls at this accuracy
/// with an error, and a limit of 100,000 overflows the stack where f is
/// infinite at an end.
fn adaptive_simpson(p: &Point) -> Outcome {
    let options = QuadOptions {
        abs_tol: REQUEST,
        rel_tol: REQUEST,
        max_evals: 50_000,
        ..QuadOptions::default()
    };
    let result = scirs2_integrate::quad(integrand(p), p.scalar("a"), p.scalar("b"), Some(options));
    outcome(result, |r| r.value)
}

/// `scipy.integrate.quad` on the crate's adaptive Gauss-Kronrod `quad_vec`
/// for a vector of one element, with 200 subintervals (50 by default). More
/// do not change which points fail (finding 226), and the crate adds up every
/// subinterval at each step, so that 1,000 take over 30 s in a debug build.
fn gauss_kronrod(p: &Point) -> Outcome {
    let f = integrand(p);
    let options = QuadVecOptions {
        epsabs: REQUEST,
        epsrel: REQUEST,
        limit: 200,
        ..QuadVecOptions::default()
    };
    let result = quad_vec(
        |x| arr1(&[f(x)]),
        p.scalar("a"),
        p.scalar("b"),
        Some(options),
    );
    outcome(result, |r| r.integral[0])
}

/// `scipy.integrate.quad` on the crate's `tanhsinh`, which also takes
/// infinite ranges.
fn tanh_sinh(p: &Point) -> Outcome {
    let options = TanhSinhOptions {
        atol: REQUEST,
        rtol: REQUEST,
        ..TanhSinhOptions::default()
    };
    let result = tanhsinh(integrand(p), p.scalar("a"), p.scalar("b"), Some(options));
    outcome(result, |r| r.integral)
}

/// The tolerances for `cubature` and `nquad`.
fn cubature_options() -> CubatureOptions<f64> {
    CubatureOptions {
        abs_tol: REQUEST,
        rel_tol: REQUEST,
        ..CubatureOptions::default()
    }
}

/// `scipy.integrate.quad` over an infinite range on the crate's `cubature` in
/// one dimension, its other function that takes infinite limits.
fn infinite_cubature(p: &Point) -> Outcome {
    let bound = |v: f64| match v {
        f64::INFINITY => Bound::PosInf,
        f64::NEG_INFINITY => Bound::NegInf,
        _ => Bound::Finite(v),
    };
    let f = integrand(p);
    let result = cubature(
        |x: &Array1<f64>| f(x[0]),
        &[(bound(p.scalar("a")), bound(p.scalar("b")))],
        Some(cubature_options()),
    );
    outcome(result, |r| r.value)
}

/// `scipy.integrate.dblquad` with constant limits on the crate's `nquad`.
fn dblquad(p: &Point) -> Outcome {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    let result = nquad(
        |v: &[f64]| two_variables(kind, s, t, v[0], v[1]),
        &[
            (p.scalar("a"), p.scalar("b")),
            (p.scalar("c"), p.scalar("d")),
        ],
        Some(cubature_options()),
    );
    outcome(result, |r| r.value)
}

fn trapezoid(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    Outcome::scalar(scirs2_integrate::trapezoid(f, a, b, steps as usize))
}

fn simpson(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    outcome(
        scirs2_integrate::simpson(f, a, b, steps as usize),
        |value| *value,
    )
}

/// One of the crate's rules on a number of equal steps from a to b.
type Rule = fn(u32, f64, f64, &dyn Fn(f64) -> f64) -> Outcome;

/// `scipy.integrate.trapezoid(y, dx=dx)` or `simpson(y, dx=dx)`. The crate takes a
/// function and no samples, so it gets the samples as a function ([`Samples`]).
fn sampled(p: &Point, rule: Rule) -> Outcome {
    let s = Samples::new(&p.inputs["y"], p.scalar("repeats"), p.scalar("dx"));
    rule(s.steps(), 0.0, s.end(), &|x| s.at(x))
}

/// The same rules for one of the datasets' functions, the crate's own interface.
fn function(p: &Point, rule: Rule) -> Outcome {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    // A whole number up to a million.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let steps = p.scalar("n") as u32;
    rule(steps, p.scalar("a"), p.scalar("b"), &|x| {
        one_variable(kind, s, t, x)
    })
}

#[test]
fn scirs2_integrate_matches_reference() {
    let results = [
        Check {
            function: "scirs2_integrate::quad",
            dataset: "quad",
            expected: &[Expected {
                finding: "225-scirs2-integrate-quad",
                points: expected::QUAD,
            }],
        }
        .run(adaptive_simpson),
        Check {
            function: "scirs2_integrate::quad_vec::quad_vec",
            dataset: "quad",
            expected: &[Expected {
                finding: "226-scirs2-integrate-quad-vec",
                points: expected::QUAD_VEC,
            }],
        }
        .run(gauss_kronrod),
        Check {
            function: "scirs2_integrate::tanhsinh::tanhsinh",
            dataset: "quad",
            expected: &[Expected {
                finding: "227-scirs2-integrate-tanhsinh",
                points: expected::TANHSINH,
            }],
        }
        .run(tanh_sinh),
        Check {
            function: "scirs2_integrate::tanhsinh::tanhsinh",
            dataset: "quad_inf",
            expected: &[Expected {
                finding: "227-scirs2-integrate-tanhsinh",
                points: expected::TANHSINH_INF,
            }],
        }
        .run(tanh_sinh),
        Check {
            function: "scirs2_integrate::cubature::cubature",
            dataset: "quad_inf",
            expected: &[Expected {
                finding: "109-scirs2-integrate-nquad",
                points: expected::CUBATURE_INF,
            }],
        }
        .run(infinite_cubature),
        Check {
            function: "scirs2_integrate::cubature::nquad",
            dataset: "dblquad",
            expected: &[Expected {
                finding: "109-scirs2-integrate-nquad",
                points: expected::NQUAD,
            }],
        }
        .run(dblquad),
        Check {
            function: "scirs2_integrate::trapezoid",
            dataset: "trapezoid",
            expected: &[Expected {
                finding: "229-scirs2-integrate-trapezoid-simpson-summation",
                points: expected::TRAPEZOID,
            }],
        }
        .run(|p| sampled(p, trapezoid)),
        Check {
            function: "scirs2_integrate::simpson",
            dataset: "simpson",
            expected: &[Expected {
                finding: "229-scirs2-integrate-trapezoid-simpson-summation",
                points: expected::SIMPSON,
            }],
        }
        .run(|p| sampled(p, simpson)),
        Check {
            function: "scirs2_integrate::trapezoid",
            dataset: "trapezoid_function",
            expected: &[],
        }
        .run(|p| function(p, trapezoid)),
        Check {
            function: "scirs2_integrate::simpson",
            dataset: "simpson_function",
            expected: &[],
        }
        .run(|p| function(p, simpson)),
    ];
    finish("scirs2-integrate", &results);
}
