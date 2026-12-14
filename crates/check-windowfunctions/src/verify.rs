use harness::{Check, Expected, Outcome, Point, finish};
use windowfunctions::{Symmetry, WindowFunction, window};

use crate::expected;

/// `scipy.signal.windows.hann(M, sym)` on the crate's `window(M, Hann, ..)`,
/// with `Symmetry::Symmetric` for sym 1 and `Symmetry::Periodic` for sym 0.
fn hann(p: &Point) -> Outcome {
    // The inputs are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let m = p.scalar("m") as usize;
    let symmetry = if p.scalar("sym") > 0.5 {
        Symmetry::Symmetric
    } else {
        Symmetry::Periodic
    };
    Outcome::Value(vec![window(m, WindowFunction::Hann, symmetry).collect()])
}

#[test]
fn windowfunctions_matches_reference() {
    let results = [Check {
        function: "windowfunctions::window (Hann)",
        dataset: "hann",
        expected: &[Expected {
            finding: "129-windowfunctions-hann-short",
            points: expected::HANN,
        }],
    }
    .run(hann)];
    finish("windowfunctions", &results);
}
