use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use savgol_rs::{SavGolInput, savgol_filter};

use crate::expected;

/// The points of `savgol_filter` that the crate covers: mode "interp" (coded 0).
fn interp_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "savgol_filter").expect("savgol_filter");
    data.points.retain(|p| p.scalar("mode") < 0.5);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the savgol_filter grid with mode interp (0), {} of them: the crate has no \
         other mode. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// `scipy.signal.savgol_filter(x, window_length, polyorder, deriv, delta)`. The crate has no
/// spacing: its derivative is per sample, so it is divided by delta^deriv (a power of 2 here,
/// exact).
fn filter(p: &Point) -> Outcome {
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let [window_length, poly_order, derivative] =
        ["window", "polyorder", "deriv"].map(|k| p.scalar(k) as usize);
    let step = p.scalar("delta").powf(p.scalar("deriv"));
    match savgol_filter(&SavGolInput {
        data: &p.inputs["x"],
        window_length,
        poly_order,
        derivative,
    }) {
        Ok(y) => Outcome::Value(vec![y.iter().map(|v| v / step).collect()]),
        Err(e) => Outcome::Error(e),
    }
}

#[test]
fn savgol_rs_matches_reference() {
    let results = [
        Check {
            function: "savgol_rs::savgol_filter",
            dataset: "savgol_filter",
            expected: &[],
        }
        .run_on(interp_points(), filter),
        Check {
            function: "savgol_rs::savgol_filter",
            dataset: "savgol_filter_high",
            expected: &[
                Expected {
                    finding: "273-savgol-rs-high-degree",
                    points: expected::SAVGOL_FILTER_HIGH_DIGITS,
                },
                Expected {
                    finding: "274-savgol-rs-derivative-above-degree",
                    points: expected::SAVGOL_FILTER_HIGH_DERIV,
                },
            ],
        }
        .run(filter),
    ];
    finish("savgol-rs", &results);
}
