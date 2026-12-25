use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use statskit::{mann_whitney, wilcoxon};

use crate::expected;

/// The largest number of nonzero differences for which `wilcoxon` takes the exact distribution,
/// where no two of them have the same size (its documentation).
const EXACT_UP_TO: usize = 20;

/// The signed-rank method that `wilcoxon` documents for these differences, as the dataset codes
/// it: 1 exact, 3 normal approximation without the continuity correction.
fn documented_method(d: &[f64]) -> f64 {
    let mut sizes: Vec<f64> = d.iter().map(|v| v.abs()).filter(|v| *v > 0.0).collect();
    sizes.sort_by(f64::total_cmp);
    let ties = sizes.windows(2).any(|w| w[0].to_bits() == w[1].to_bits());
    if sizes.len() <= EXACT_UP_TO && !ties {
        1.0
    } else {
        3.0
    }
}

/// The wilcoxon points that the function documents: two-sided, zeros left out, and the one method
/// that it takes for the sample; without the output `w_plus`, since it returns min(W+, W-).
fn signed_rank_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "wilcoxon").expect("wilcoxon");
    data.points.retain(|p| {
        let method = documented_method(&p.inputs["d"]);
        [
            p.scalar("alternative"),
            p.scalar("zero_method"),
            p.scalar("method") - method,
        ]
        .iter()
        .all(|v| v.abs() < 0.5)
    });
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "w_plus");
    data.header.grid = format!(
        "the two-sided points without zeros in the ranks (zero_method 0) and with the method that \
         the function takes (exact for up to 20 nonzero differences without ties, else the normal \
         approximation without the continuity correction), {} of them, without the output w_plus: \
         the function returns min(W+, W-). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The two-sided points with the continuity correction, without the statistic: the function has
/// nothing else and returns min(U1, U2), as SciPy's older versions did.
fn rank_sum_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "mannwhitneyu").expect("mannwhitneyu");
    data.points.retain(|p| {
        p.scalar("alternative").abs() < 0.5 && (1.5..2.5).contains(&p.scalar("method"))
    });
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "statistic");
    data.header.grid = format!(
        "the two-sided points of the normal approximation with the continuity correction (method \
         2), {} of them, without the output statistic: the function returns min(U1, U2). The full \
         grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// The level of the crate's `significant` flag, which no point judges.
const ALPHA: f64 = 0.05;

fn signed_rank(p: &Point) -> Outcome {
    let d = &p.inputs["d"];
    let r = wilcoxon(d, &vec![0.0; d.len()], ALPHA);
    Outcome::Value(vec![vec![r.statistic], vec![r.p_value]])
}

#[test]
fn statskit_matches_reference() {
    let results = [
        Check {
            function: "statskit::wilcoxon",
            dataset: "wilcoxon",
            expected: &[Expected {
                finding: "275-statskit-normal-p-values",
                points: expected::WILCOXON,
            }],
        }
        .run_on(signed_rank_points(), signed_rank),
        Check {
            function: "statskit::mann_whitney (p-value)",
            dataset: "mannwhitneyu",
            expected: &[Expected {
                finding: "275-statskit-normal-p-values",
                points: expected::MANN_WHITNEY,
            }],
        }
        .run_on(rank_sum_points(), |p| {
            Outcome::scalar(mann_whitney(&p.inputs["x"], &p.inputs["y"], ALPHA).p_value)
        }),
    ];
    finish("statskit", &results);
}
