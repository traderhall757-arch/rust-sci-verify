use harness::{Check, Outcome, Point, finish};
use idsp::iir::response::freqz;

/// `scipy.signal.freqz(b, a, worN=f, fs=2)`, one call for each frequency. The crate's frequency
/// is in units of the sample rate, half the dataset's.
fn response(p: &Point) -> Outcome {
    let [b, a] = ["b", "a"].map(|k| &p.inputs[k]);
    let h = p.inputs["f"].iter().map(|f| freqz(b, a, f / 2.0));
    Outcome::Value(vec![h.flat_map(|c| [c.re(), c.im()]).collect()])
}

#[test]
fn idsp_matches_reference() {
    let results = [Check {
        function: "idsp::iir::freqz",
        dataset: "freqz",
        expected: &[],
    }
    .run(response)];
    finish("idsp", &results);
}
