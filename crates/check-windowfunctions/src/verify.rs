use harness::{Check, Expected, Outcome, Point, finish};
use windowfunctions::{Symmetry, WindowFunction, window};

use crate::expected;

/// A point's length, and whether its window is symmetric.
pub(crate) fn length(p: &Point) -> (usize, bool) {
    // The inputs are small whole numbers (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let m = p.scalar("m") as usize;
    (m, p.scalar("sym") > 0.5)
}

/// `scipy.signal.windows.hann(M, sym)` on the crate's `window(M, Hann, ..)`,
/// with `Symmetry::Symmetric` for sym 1 and `Symmetry::Periodic` for sym 0.
fn hann(p: &Point) -> Outcome {
    let (m, symmetric) = length(p);
    let symmetry = if symmetric {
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
