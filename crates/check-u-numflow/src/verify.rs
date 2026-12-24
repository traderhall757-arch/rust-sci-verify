use harness::{Check, Expected, Outcome, Point, finish};
use u_numflow::stats::{kurtosis_moment, skewness_moment};
use u_numflow::transforms::box_cox;

use crate::expected;

fn transform(p: &Point) -> Outcome {
    match box_cox(&p.inputs["y"], p.scalar("lmbda")) {
        Ok(t) => Outcome::Value(vec![t]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A moment statistic of the sample, or `None` as an error.
fn moments(p: &Point, f: fn(&[f64]) -> Option<f64>) -> Outcome {
    match f(&p.inputs["x"]) {
        Some(v) => Outcome::scalar(v),
        None => Outcome::Error("None".into()),
    }
}

/// Pearson's kurtosis: the crate subtracts 3, as SciPy does by default.
fn pearson_kurtosis(x: &[f64]) -> Option<f64> {
    kurtosis_moment(x).map(|excess| excess + 3.0)
}

#[test]
fn u_numflow_matches_reference() {
    let results = [
        Check {
            function: "u_numflow::transforms::box_cox",
            dataset: "boxcox",
            expected: &[Expected {
                finding: "143-u-numflow-box-cox-small-lambda",
                points: expected::BOXCOX,
            }],
        }
        .run(transform),
        Check {
            function: "u_numflow::stats::skewness_moment",
            dataset: "skew",
            expected: &[
                Expected {
                    finding: "237-u-numflow-skewness-kurtosis",
                    points: expected::SKEW_SIZE,
                },
                Expected {
                    finding: "237-u-numflow-skewness-kurtosis",
                    points: expected::SKEW_CONSTANT,
                },
            ],
        }
        .run(|p| moments(p, skewness_moment)),
        Check {
            function: "u_numflow::stats::skewness_moment",
            dataset: "skew_offset",
            expected: &[Expected {
                finding: "237-u-numflow-skewness-kurtosis",
                points: expected::SKEW_OFFSET,
            }],
        }
        .run(|p| moments(p, skewness_moment)),
        Check {
            function: "u_numflow::stats::kurtosis_moment (plus 3)",
            dataset: "kurtosis",
            expected: &[
                Expected {
                    finding: "237-u-numflow-skewness-kurtosis",
                    points: expected::KURTOSIS_SIZE,
                },
                Expected {
                    finding: "237-u-numflow-skewness-kurtosis",
                    points: expected::KURTOSIS_CONSTANT,
                },
            ],
        }
        .run(|p| moments(p, pearson_kurtosis)),
        Check {
            function: "u_numflow::stats::kurtosis_moment (plus 3)",
            dataset: "kurtosis_offset",
            expected: &[Expected {
                finding: "237-u-numflow-skewness-kurtosis",
                points: expected::KURTOSIS_OFFSET,
            }],
        }
        .run(|p| moments(p, pearson_kurtosis)),
    ];
    finish("u-numflow", &results);
}
