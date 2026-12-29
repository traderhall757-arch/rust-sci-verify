//! The calls of the integration functions, for a crate of the release's interface: the release
//! itself, and `scirs2_integrate_fix` with the patch in `fixes/scirs2-integrate/`.

use harness::Outcome;

/// The accuracy every call asks for, absolute and relative.
pub(crate) const REQUEST: f64 = 1e-10;

/// The value of a result, or the crate's error.
pub(crate) fn outcome<R, E: ToString>(result: Result<R, E>, value: impl Fn(&R) -> f64) -> Outcome {
    match result {
        Ok(r) => Outcome::scalar(value(&r)),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A module `$name` with the calls to the crate `$target`.
macro_rules! calls {
    ($name:ident, $target:ident) => {
        pub(crate) mod $name {
            use harness::{Outcome, Point};
            use integrands::{
                Samples, bell_curve_with_ripple, ln_one_variable, one_variable, two_variables,
            };
            use scirs2_core::ndarray::{Array1, arr1};
            use $target::cubature::{Bound, CubatureOptions, cubature, nquad};
            use $target::quad::QuadOptions;
            use $target::quad_vec::{QuadVecOptions, quad_vec};
            use $target::tanhsinh::{TanhSinhOptions, tanhsinh};

            use super::{REQUEST, Rule, outcome};

            /// The dataset's integrand of one variable.
            fn integrand(p: &Point) -> impl Fn(f64) -> f64 + Copy + use<> {
                let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
                move |x| one_variable(kind, s, t, x)
            }

            /// `scipy.integrate.quad` on the crate's `quad`, with `max_evals` 50,000: the default
            /// of 500 ends most calls of the release at this accuracy with an error, and a limit of
            /// 100,000 overflows its stack where f is infinite at an end.
            pub(crate) fn adaptive(p: &Point) -> Outcome {
                let options = QuadOptions {
                    abs_tol: REQUEST,
                    rel_tol: REQUEST,
                    max_evals: 50_000,
                    ..QuadOptions::default()
                };
                let result =
                    $target::quad(integrand(p), p.scalar("a"), p.scalar("b"), Some(options));
                outcome(result, |r| r.value)
            }

            /// `scipy.integrate.quad` on the crate's adaptive Gauss-Kronrod `quad_vec` for a vector
            /// of one element, with 200 subintervals (50 by default). More do not change which
            /// points of the release fail (finding 226), and it adds up every subinterval at each step,
            /// so that 1,000 take over 30 s in a debug build.
            pub(crate) fn gauss_kronrod(p: &Point) -> Outcome {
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

            /// The options for `tanhsinh`.
            fn tanhsinh_options() -> TanhSinhOptions {
                TanhSinhOptions {
                    atol: REQUEST,
                    rtol: REQUEST,
                    ..TanhSinhOptions::default()
                }
            }

            /// `scipy.integrate.quad` on the crate's `tanhsinh`, which also takes infinite ranges.
            pub(crate) fn tanh_sinh(p: &Point) -> Outcome {
                let (a, b) = (p.scalar("a"), p.scalar("b"));
                let result = tanhsinh(integrand(p), a, b, Some(tanhsinh_options()));
                outcome(result, |r| r.integral)
            }

            /// The same for the integrand of `quad_line`.
            pub(crate) fn tanh_sinh_line(p: &Point) -> Outcome {
                let (s, t) = (p.scalar("p"), p.scalar("q"));
                let f = |x| bell_curve_with_ripple(s, t, x);
                let (a, b) = (p.scalar("a"), p.scalar("b"));
                let result = tanhsinh(f, a, b, Some(tanhsinh_options()));
                outcome(result, |r| r.integral)
            }

            /// `scipy.integrate.tanhsinh(log=True)`.
            pub(crate) fn tanh_sinh_log(p: &Point) -> Outcome {
                let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
                let f = |x| ln_one_variable(kind, s, t, x);
                let options = TanhSinhOptions {
                    log: true,
                    ..tanhsinh_options()
                };
                let result = tanhsinh(f, p.scalar("a"), p.scalar("b"), Some(options));
                outcome(result, |r| r.integral)
            }

            /// The options for `cubature` and `nquad`, with a million evaluations (50,000 by
            /// default): the release does not look at this number, and an accuracy of 1e-10 takes the
            /// fix up to a quarter of it in two dimensions.
            fn cubature_options() -> CubatureOptions<f64> {
                CubatureOptions {
                    abs_tol: REQUEST,
                    rel_tol: REQUEST,
                    max_evals: 1_000_000,
                    ..CubatureOptions::default()
                }
            }

            /// `scipy.integrate.quad` over an infinite range on the crate's `cubature` in one
            /// dimension, its other function that takes infinite limits.
            pub(crate) fn infinite_cubature(p: &Point) -> Outcome {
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
            pub(crate) fn dblquad(p: &Point) -> Outcome {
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

            pub(crate) fn trapezoid(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
                Outcome::scalar($target::trapezoid(f, a, b, steps as usize))
            }

            pub(crate) fn simpson(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
                outcome($target::simpson(f, a, b, steps as usize), |value| *value)
            }

            /// `scipy.integrate.trapezoid(y, dx=dx)` or `simpson(y, dx=dx)`. The crate takes a
            /// function and no samples, so it gets the samples as a function ([`Samples`]).
            pub(crate) fn sampled(p: &Point, rule: Rule) -> Outcome {
                let s = Samples::new(&p.inputs["y"], p.scalar("repeats"), p.scalar("dx"));
                rule(s.steps(), 0.0, s.end(), &|x| s.at(x))
            }

            /// The same rules for one of the datasets' functions, the crate's own interface.
            pub(crate) fn function(p: &Point, rule: Rule) -> Outcome {
                // A whole number up to a million.
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let steps = p.scalar("n") as u32;
                rule(steps, p.scalar("a"), p.scalar("b"), &integrand(p))
            }
        }
    };
}

/// One of the crate's rules on a number of equal steps from a to b.
pub(crate) type Rule = fn(u32, f64, f64, &dyn Fn(f64) -> f64) -> Outcome;

calls!(release, scirs2_integrate);
calls!(patched, scirs2_integrate_fix);
