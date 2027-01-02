use harness::{Check, Expected, Outcome, Point, finish};
use u_numflow::stats::{kurtosis, kurtosis_moment, skewness, skewness_moment};
use u_numflow::transforms::{box_cox, inverse_box_cox};

use crate::expected;

fn transform(p: &Point) -> Outcome {
    match box_cox(&p.inputs["y"], p.scalar("lmbda")) {
        Ok(t) => Outcome::Value(vec![t]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn inverse(p: &Point) -> Outcome {
    match inverse_box_cox(&[p.scalar("y")], p.scalar("lmbda")) {
        Ok(y) => Outcome::scalar(y[0]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A moment statistic of the sample, or `None` as an error.
pub(crate) fn moments(p: &Point, f: impl Fn(&[f64]) -> Option<f64>) -> Outcome {
    match f(&p.inputs["x"]) {
        Some(v) => Outcome::scalar(v),
        None => Outcome::Error("None".into()),
    }
}

/// Pearson's kurtosis: the crate subtracts 3, as SciPy does by default.
pub(crate) fn pearson(excess: Option<f64>) -> Option<f64> {
    excess.map(|g2| g2 + 3.0)
}

/// A sample's length as a double.
#[expect(clippy::cast_precision_loss)]
fn length(x: &[f64]) -> f64 {
    x.len() as f64
}

/// The moment coefficient of skewness from the one that `adjusted` corrects for the size of the sample,
/// `G1 = g1 sqrt(n (n - 1)) / (n - 2)`.
pub(crate) fn skewness_from_adjusted(
    x: &[f64],
    adjusted: fn(&[f64]) -> Option<f64>,
) -> Option<f64> {
    let n = length(x);
    adjusted(x).map(|g| g * (n - 2.0) / (n * (n - 1.0)).sqrt())
}

/// Pearson's kurtosis from the excess that `adjusted` corrects for the size of the sample,
/// `G2 = (n - 1) ((n + 1) g2 + 6) / ((n - 2) (n - 3))`.
pub(crate) fn kurtosis_from_adjusted(
    x: &[f64],
    adjusted: fn(&[f64]) -> Option<f64>,
) -> Option<f64> {
    let n = length(x);
    pearson(adjusted(x).map(|g| (g * (n - 2.0) * (n - 3.0) / (n - 1.0) - 6.0) / (n + 1.0)))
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
        .run(|p| moments(p, |x| pearson(kurtosis_moment(x)))),
        Check {
            function: "u_numflow::stats::kurtosis_moment (plus 3)",
            dataset: "kurtosis_offset",
            expected: &[Expected {
                finding: "237-u-numflow-skewness-kurtosis",
                points: expected::KURTOSIS_OFFSET,
            }],
        }
        .run(|p| moments(p, |x| pearson(kurtosis_moment(x)))),
        Check {
            function: "u_numflow::transforms::inverse_box_cox",
            dataset: "inv_boxcox",
            expected: &[Expected {
                finding: "341-u-numflow-inverse-box-cox",
                points: expected::INV_BOXCOX,
            }],
        }
        .run(inverse),
        Check {
            function: "u_numflow::stats::skewness (without the adjustment)",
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
        .run(|p| moments(p, |x| skewness_from_adjusted(x, skewness))),
        Check {
            function: "u_numflow::stats::skewness (without the adjustment)",
            dataset: "skew_offset",
            expected: &[Expected {
                finding: "237-u-numflow-skewness-kurtosis",
                points: expected::SKEW_OFFSET,
            }],
        }
        .run(|p| moments(p, |x| skewness_from_adjusted(x, skewness))),
        Check {
            function: "u_numflow::stats::kurtosis (without the adjustment, plus 3)",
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
        .run(|p| moments(p, |x| kurtosis_from_adjusted(x, kurtosis))),
        Check {
            function: "u_numflow::stats::kurtosis (without the adjustment, plus 3)",
            dataset: "kurtosis_offset",
            expected: &[Expected {
                finding: "237-u-numflow-skewness-kurtosis",
                points: expected::KURTOSIS_OFFSET,
            }],
        }
        .run(|p| moments(p, |x| kurtosis_from_adjusted(x, kurtosis))),
    ];
    finish("u-numflow", &results);
}
