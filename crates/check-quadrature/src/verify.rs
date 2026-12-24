use harness::{Check, Expected, Outcome, Point, finish};
use integrands::one_variable;

use crate::expected;

/// `scipy.integrate.quad(f, a, b, epsabs=1e-10, epsrel=1e-10)` on the crate's
/// tanh-sinh `integrate(f, a, b, target_absolute_error)`, with the same
/// absolute target. The error estimate that comes with the value is not
/// judged (finding 090 describes it).
fn quad(p: &Point) -> Outcome {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    let f = |x: f64| one_variable(kind, s, t, x);
    Outcome::scalar(quadrature::integrate(f, p.scalar("a"), p.scalar("b"), 1e-10).integral)
}

#[test]
fn quadrature_matches_reference() {
    let results = [Check {
        function: "quadrature::integrate",
        dataset: "quad",
        expected: &[Expected {
            finding: "090-quadrature-integrate",
            points: expected::QUAD,
        }],
    }
    .run(quad)];
    finish("quadrature", &results);
}
