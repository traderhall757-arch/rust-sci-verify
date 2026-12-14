use biquad::{Coefficients, Type};
use harness::{Check, Outcome, Point, finish};

/// `scipy.signal.iirnotch(w0, Q, fs=2)` on the crate's
/// `Coefficients::from_normalized_params(Type::Notch, w0, q)`.
///
/// The two designs use different bandwidth parameters: the crate's (the
/// Audio EQ Cookbook notch) has alpha = sin(pi w0)/(2 q), SciPy's has
/// beta = tan(pi w0/(2 Q)) in its place, and the coefficients are otherwise
/// the same formulas (b = [1, -2 cos(pi w0), 1]/(1 + alpha),
/// a = [1, -2 cos(pi w0)/(1 + alpha), (1 - alpha)/(1 + alpha)]). So the
/// adapter passes q = sin(pi w0)/(2 tan(pi w0/(2 Q))), which makes alpha equal
/// beta up to rounding; the same Q in both gives a different filter (part 63).
fn notch(p: &Point) -> Outcome {
    let (w0, q) = (p.scalar("w0"), p.scalar("q"));
    let pi = std::f64::consts::PI;
    let cookbook_q = (pi * w0).sin() / (2.0 * (pi * w0 / (2.0 * q)).tan());
    match Coefficients::<f64>::from_normalized_params(Type::Notch, w0, cookbook_q) {
        Ok(c) => Outcome::Value(vec![vec![c.b0, c.b1, c.b2], vec![1.0, c.a1, c.a2]]),
        Err(e) => Outcome::Error(format!("{e:?}")),
    }
}

#[test]
fn biquad_matches_reference() {
    let results = [Check {
        function: "biquad::Coefficients::from_normalized_params(Type::Notch)",
        dataset: "iirnotch",
        expected: &[],
    }
    .run(notch)];
    finish("biquad", &results);
}
