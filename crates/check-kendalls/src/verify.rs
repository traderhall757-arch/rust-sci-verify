use std::cmp::Ordering;

use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use kendalls::tau_b_with_comparator;

use crate::expected;

/// The tau-b points of `kendalltau`: the crate has no tau-c.
fn tau_b_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "kendalltau").expect("kendalltau");
    data.points.retain(|p| p.scalar("variant") < 0.5);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the tau-b points (variant 0) of the kendalltau grid, {} of them: the crate has no tau-c. \
         The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// Kendall's tau-b and the p-value of the normal approximation. The crate returns tau and z; the
/// p-value is Phi(z), Phi(-z) or 2 Phi(-|z|) with xsf's normal distribution function.
fn tau_b(x: &[f64], y: &[f64], alternative: f64) -> Outcome {
    let compare = |a: &f64, b: &f64| a.partial_cmp(b).unwrap_or(Ordering::Greater);
    match tau_b_with_comparator(x, y, compare) {
        Ok((tau, z)) => {
            let p_value = if alternative < 0.0 {
                xsf::ndtr(z)
            } else if alternative > 0.0 {
                xsf::ndtr(-z)
            } else {
                2.0 * xsf::ndtr(-z.abs())
            };
            Outcome::Value(vec![vec![tau], vec![p_value]])
        }
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The samples of `kendalltau_long`, each repeated.
#[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn long_samples(p: &Point) -> [Vec<f64>; 2] {
    ["x", "y"].map(|k| p.inputs[k].repeat(p.scalar("repeats") as usize)) // a whole number
}

#[test]
fn kendalls_matches_reference() {
    let function = "kendalls::tau_b_with_comparator (p-value: xsf::ndtr of its z)";
    let results = [
        Check {
            function,
            dataset: "kendalltau",
            expected: &[],
        }
        .run_on(tau_b_points(), |p| {
            tau_b(&p.inputs["x"], &p.inputs["y"], p.scalar("alternative"))
        }),
        Check {
            function,
            dataset: "kendalltau_long",
            expected: &[Expected {
                finding: "272-kendalls-tau-b-long-ties",
                points: expected::KENDALLTAU_LONG,
            }],
        }
        .run(|p| {
            let [x, y] = long_samples(p);
            tau_b(&x, &y, 0.0)
        }),
    ];
    finish("kendalls", &results);
}
