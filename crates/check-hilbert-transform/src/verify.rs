use harness::{Check, Outcome, Point, finish};
use hilbert_transform::hilbert;

/// `scipy.signal.hilbert(x)` on the crate's `hilbert(x)`: the analytic signal as real and
/// imaginary parts in turn (the dataset's complex output).
fn analytic_signal(p: &Point) -> Outcome {
    let z = hilbert(&p.inputs["x"]);
    Outcome::Value(vec![z.iter().flat_map(|c| [c.re, c.im]).collect()])
}

#[test]
fn hilbert_transform_matches_reference() {
    let results = [Check {
        function: "hilbert_transform::hilbert",
        dataset: "hilbert",
        expected: &[],
    }
    .run(analytic_signal)];
    finish("hilbert_transform", &results);
}
