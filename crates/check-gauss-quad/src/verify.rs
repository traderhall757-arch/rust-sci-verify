use std::num::NonZeroU32;

use gauss_quad::{Simpson, Trapezoid};
use harness::{Check, Expected, Outcome, Point, finish};
use integrands::{Samples, one_variable};

use crate::expected;

fn trapezoid(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    let steps = NonZeroU32::new(steps).expect("at least two samples");
    Outcome::scalar(Trapezoid::new(steps).integrate(a, b, f))
}

/// The crate counts pairs of steps: it also takes the function in the middle of
/// each of its intervals.
fn simpson(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    let pairs = NonZeroU32::new(steps / 2).expect("at least three samples");
    Outcome::scalar(Simpson::new(pairs).integrate(a, b, f))
}

/// One of the crate's rules on a number of equal steps from a to b.
pub(crate) type Rule = fn(u32, f64, f64, &dyn Fn(f64) -> f64) -> Outcome;

/// `scipy.integrate.trapezoid(y, dx=dx)` or `simpson(y, dx=dx)`. The crate takes a
/// function and no samples, so it gets the samples as a function ([`Samples`]).
pub(crate) fn sampled(p: &Point, rule: Rule) -> Outcome {
    let s = Samples::new(&p.inputs["y"], p.scalar("repeats"), p.scalar("dx"));
    rule(s.steps(), 0.0, s.end(), &|x| s.at(x))
}

/// The same rules for one of the datasets' functions, the crate's own interface.
pub(crate) fn function(p: &Point, rule: Rule) -> Outcome {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    // A whole number up to a million.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let steps = p.scalar("n") as u32;
    rule(steps, p.scalar("a"), p.scalar("b"), &|x| {
        one_variable(kind, s, t, x)
    })
}

#[test]
fn gauss_quad_matches_reference() {
    let results = [
        Check {
            function: "gauss_quad::Trapezoid::integrate",
            dataset: "trapezoid",
            expected: &[Expected {
                finding: "107-gauss-quad-simpson-summation",
                points: expected::TRAPEZOID,
            }],
        }
        .run(|p| sampled(p, trapezoid)),
        Check {
            function: "gauss_quad::Simpson::integrate",
            dataset: "simpson",
            expected: &[Expected {
                finding: "107-gauss-quad-simpson-summation",
                points: expected::SIMPSON,
            }],
        }
        .run(|p| sampled(p, simpson)),
        Check {
            function: "gauss_quad::Trapezoid::integrate",
            dataset: "trapezoid_function",
            expected: &[],
        }
        .run(|p| function(p, trapezoid)),
        Check {
            function: "gauss_quad::Simpson::integrate",
            dataset: "simpson_function",
            expected: &[],
        }
        .run(|p| function(p, simpson)),
    ];
    finish("gauss-quad", &results);
}
