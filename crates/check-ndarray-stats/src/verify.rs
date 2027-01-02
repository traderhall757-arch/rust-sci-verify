use harness::{Check, Expected, Outcome, Point, finish};
use ndarray::ArrayView1;
use ndarray_stats::SummaryStatisticsExt;
use ndarray_stats::errors::EmptyInput;

use crate::expected;

pub(crate) fn scalar(r: Result<f64, EmptyInput>) -> Outcome {
    match r {
        Ok(v) => Outcome::scalar(v),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn skewness(p: &Point) -> Outcome {
    scalar(ArrayView1::from(&p.inputs["x"]).skewness())
}

/// Pearson's kurtosis, without the 3 that scipy subtracts by default.
fn kurtosis(p: &Point) -> Outcome {
    scalar(ArrayView1::from(&p.inputs["x"]).kurtosis())
}

/// `x` repeated `repeats` times.
pub(crate) fn repeated(p: &Point) -> Vec<f64> {
    // A whole number of at most 1e6 (checked by the generator's tests).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let times = p.scalar("repeats") as usize;
    p.inputs["x"].repeat(times)
}

fn geometric_mean(p: &Point) -> Outcome {
    scalar(ArrayView1::from(&repeated(p)).geometric_mean())
}

#[test]
fn ndarray_stats_matches_reference() {
    let results = [
        Check {
            function: "ndarray_stats::SummaryStatisticsExt::skewness",
            dataset: "skew",
            expected: &[
                Expected {
                    finding: "181-ndarray-stats-skewness-extreme-size",
                    points: expected::SKEW_SIZE,
                },
                Expected {
                    finding: "181-ndarray-stats-skewness-extreme-size",
                    points: expected::SKEW_CONSTANT,
                },
            ],
        }
        .run(skewness),
        Check {
            function: "ndarray_stats::SummaryStatisticsExt::skewness",
            dataset: "skew_offset",
            expected: &[Expected {
                finding: "180-ndarray-stats-skewness-correction",
                points: expected::SKEW_OFFSET,
            }],
        }
        .run(skewness),
        Check {
            function: "ndarray_stats::SummaryStatisticsExt::geometric_mean",
            dataset: "gmean",
            expected: &[Expected {
                finding: "182-ndarray-stats-geometric-mean",
                points: expected::GMEAN,
            }],
        }
        .run(geometric_mean),
        Check {
            function: "ndarray_stats::SummaryStatisticsExt::geometric_mean",
            dataset: "gmean_wide",
            expected: &[Expected {
                finding: "182-ndarray-stats-geometric-mean",
                points: expected::GMEAN_WIDE,
            }],
        }
        .run(geometric_mean),
        Check {
            function: "ndarray_stats::SummaryStatisticsExt::kurtosis",
            dataset: "kurtosis",
            expected: &[
                Expected {
                    finding: "181-ndarray-stats-skewness-extreme-size",
                    points: expected::KURTOSIS_CONSTANT,
                },
                Expected {
                    finding: "181-ndarray-stats-skewness-extreme-size",
                    points: expected::KURTOSIS_SIZE,
                },
            ],
        }
        .run(kurtosis),
        Check {
            function: "ndarray_stats::SummaryStatisticsExt::kurtosis",
            dataset: "kurtosis_offset",
            expected: &[Expected {
                finding: "180-ndarray-stats-skewness-correction",
                points: expected::KURTOSIS_OFFSET,
            }],
        }
        .run(kurtosis),
    ];
    finish("ndarray-stats", &results);
}
