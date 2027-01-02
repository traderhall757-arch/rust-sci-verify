use std::cell::Cell;

use harness::{Check, Expected, Outcome, Point, finish};
use integrands::{Samples, one_variable};
use numeris::DynMatrix;
use numeris::imageproc::{BorderMode, median_filter};
use numeris::quad::adaptive_simpson;

use crate::expected;

/// `scipy.signal.medfilt(x, kernel_size=k)` on a rows x cols array on the
/// crate's `imageproc::median_filter(src, radius, BorderMode::Zero)`: the
/// crate's square window of side 2 radius + 1 is SciPy's k x k kernel for
/// odd k, and `BorderMode::Zero` counts samples outside the array as 0, as
/// SciPy does. Input and output flattened row by row.
fn medfilt(p: &Point) -> Outcome {
    // The shape and kernel are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let (rows, cols, k) = (
        p.scalar("rows") as usize,
        p.scalar("cols") as usize,
        p.scalar("k") as usize,
    );
    let src = DynMatrix::from_rows(rows, cols, &p.inputs["x"]);
    let out = median_filter(&src, k / 2, BorderMode::Zero);
    let y = (0..rows)
        .flat_map(|i| (0..cols).map(move |j| (i, j)))
        .map(|(i, j)| out[(i, j)])
        .collect();
    Outcome::Value(vec![y])
}

/// `scipy.integrate.quad(f, a, b, epsabs=1e-10, epsrel=1e-10)` on the crate's
/// `quad::adaptive_simpson(f, a, b, tol)`, with the same absolute tolerance.
/// The crate limits how often a piece is halved (50 times) but not the number
/// of pieces, so an integrand that oscillates without end keeps it busy for
/// ever: a million evaluations, far more than any point needs, end the call
/// with a panic, which is crate wrong.
fn quad(p: &Point) -> Outcome {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    let evaluations = Cell::new(0);
    let f = |x: f64| {
        evaluations.set(evaluations.get() + 1);
        assert!(evaluations.get() <= 1_000_000, "over a million evaluations");
        one_variable(kind, s, t, x)
    };
    match adaptive_simpson(f, p.scalar("a"), p.scalar("b"), 1e-10) {
        Ok(y) => Outcome::scalar(y),
        Err(e) => Outcome::Error(format!("{e:?}")),
    }
}

fn trapezoid(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    Outcome::scalar(numeris::quad::trapezoid(f, a, b, steps as usize))
}

fn simpson(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    Outcome::scalar(numeris::quad::simpson(f, a, b, steps as usize))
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
fn numeris_matches_reference() {
    let results = [
        Check {
            function: "numeris::imageproc::median_filter(BorderMode::Zero)",
            dataset: "medfilt",
            expected: &[],
        }
        .run(medfilt),
        Check {
            function: "numeris::quad::adaptive_simpson",
            dataset: "quad",
            expected: &[
                Expected {
                    finding: "224-numeris-adaptive-simpson",
                    points: expected::QUAD_PERIODS,
                },
                Expected {
                    finding: "224-numeris-adaptive-simpson",
                    points: expected::QUAD_ERROR,
                },
            ],
        }
        .run(quad),
        Check {
            function: "numeris::quad::trapezoid",
            dataset: "trapezoid",
            expected: &[Expected {
                finding: "228-numeris-trapezoid-simpson-summation",
                points: expected::TRAPEZOID,
            }],
        }
        .run(|p| sampled(p, trapezoid)),
        Check {
            function: "numeris::quad::simpson",
            dataset: "simpson",
            expected: &[Expected {
                finding: "228-numeris-trapezoid-simpson-summation",
                points: expected::SIMPSON,
            }],
        }
        .run(|p| sampled(p, simpson)),
        Check {
            function: "numeris::quad::trapezoid",
            dataset: "trapezoid_function",
            expected: &[],
        }
        .run(|p| function(p, trapezoid)),
        Check {
            function: "numeris::quad::simpson",
            dataset: "simpson_function",
            expected: &[],
        }
        .run(|p| function(p, simpson)),
    ];
    finish("numeris", &results);
}
