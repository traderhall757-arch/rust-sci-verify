use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use welch_sde::{Build, SpectralDensity};

use crate::expected;

/// The grid's builder arguments (`reference/rsv_reference/functions.py`,
/// `_WELCH_SDE_CASES`): signal length n, requested segments k, overlap
/// fraction a. The generator derived each point's nperseg, noverlap and nfft
/// from them with the crate's rule; every n is different, so n finds the
/// arguments (`builder_reproduces_every_point` checks the segments).
pub(crate) const CASES: [(usize, usize, f64); 12] = [
    (200, 4, 0.1),
    (55, 7, 0.5),
    (64, 4, 0.5),
    (40, 4, 0.5),
    (50, 3, 0.25),
    (48, 2, 0.0),
    (52, 5, 0.25),
    (46, 5, 0.75),
    (19, 4, 0.5),
    (26, 4, 0.75),
    (23, 7, 0.5),
    (17, 7, 0.75),
];

fn build(x: &[f64]) -> SpectralDensity<'_, f64> {
    let (_, k, a) = CASES
        .iter()
        .find(|(n, _, _)| *n == x.len())
        .expect("the signal length is one of the grid's");
    SpectralDensity::builder(x, 1.0)
        .n_segment(*k)
        .overlap(*a)
        .build()
}

/// The dataset's `welch` (SciPy's Welch density with welch-sde's conventions)
/// on the crate's `SpectralDensity::periodogram` and `Periodogram::frequency`,
/// built with fs = 1 and the grid's segment count and overlap.
fn density(p: &Point) -> Outcome {
    let x = &p.inputs["x"];
    let psd = build(x).periodogram();
    Outcome::Value(vec![psd.frequency(), psd.to_vec()])
}

/// The overlap the crate uses, from its `Display` ("overlap size").
fn overlap(w: &SpectralDensity<'_, f64>) -> f64 {
    let text = w.to_string();
    let line = text
        .lines()
        .find(|l| l.contains("overlap size"))
        .expect("Display shows the overlap");
    let value = line.rsplit(':').next().expect("a value").trim();
    value.parse().expect("a whole number")
}

#[test]
fn builder_reproduces_every_point() {
    let data = Dataset::load(&workspace_root(), "welch").expect("load welch");
    for p in &data.points {
        let w = build(&p.inputs["x"]);
        // Small whole numbers: exact as doubles.
        #[allow(clippy::cast_precision_loss)]
        let got = (w.segment_size as f64, overlap(&w), w.dft_size as f64);
        let want = (p.scalar("nperseg"), p.scalar("noverlap"), p.scalar("nfft"));
        assert!(
            got.0.to_bits() == want.0.to_bits()
                && got.1.to_bits() == want.1.to_bits()
                && got.2.to_bits() == want.2.to_bits(),
            "n = {}: crate {got:?}, dataset {want:?}",
            p.inputs["x"].len()
        );
    }
}

#[test]
fn welch_sde_matches_reference() {
    let results = [Check {
        function: "welch_sde::SpectralDensity::periodogram",
        dataset: "welch",
        expected: &[Expected {
            finding: "094-welch-sde",
            points: expected::WELCH,
        }],
    }
    .run(density)];
    finish("welch-sde", &results);
}
