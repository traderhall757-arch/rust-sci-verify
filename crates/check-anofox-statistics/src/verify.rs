use anofox_statistics::correlation::{
    CorrelationResult, KendallVariant, kendall, pearson, spearman,
};
use harness::{Check, Dataset, Expected, Outcome, finish, workspace_root};

use crate::expected;

/// The two-sided points of a dataset: the crate's correlation tests take no
/// alternative. The report counts only these points, and its grid line says so.
fn two_sided(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{name}: {e}"));
    data.points.retain(|p| p.scalar("alternative") == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the two-sided points of the {name} grid (alternative 0), {} of its points: the crate \
         has no one-sided test. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

fn coefficient_and_pvalue(r: anofox_statistics::Result<CorrelationResult>) -> Outcome {
    match r {
        Ok(r) => Outcome::Value(vec![vec![r.estimate], vec![r.p_value]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

#[test]
fn anofox_statistics_matches_reference() {
    let results = [
        Check {
            function: "anofox_statistics::correlation::pearson",
            dataset: "pearsonr",
            expected: &[
                Expected {
                    finding: "088-anofox-statistics-correlation-p-value",
                    points: expected::PEARSON_LINE,
                },
                Expected {
                    finding: "169-anofox-statistics-pearson-scale",
                    points: expected::PEARSON_SCALE,
                },
                Expected {
                    finding: "170-anofox-statistics-correlation-constant",
                    points: expected::PEARSON_CONSTANT,
                },
            ],
        }
        .run_on(two_sided("pearsonr"), |p| {
            coefficient_and_pvalue(pearson(&p.inputs["x"], &p.inputs["y"], None))
        }),
        Check {
            function: "anofox_statistics::correlation::pearson",
            dataset: "pearsonr_near",
            expected: &[Expected {
                finding: "088-anofox-statistics-correlation-p-value",
                points: expected::PEARSON_NEAR,
            }],
        }
        .run(|p| match pearson(&p.inputs["x"], &p.inputs["y"], None) {
            Ok(r) => Outcome::scalar(r.p_value),
            Err(e) => Outcome::Error(e.to_string()),
        }),
        Check {
            function: "anofox_statistics::correlation::spearman",
            dataset: "spearmanr",
            expected: &[
                Expected {
                    finding: "088-anofox-statistics-correlation-p-value",
                    points: expected::SPEARMAN_SWAPPED,
                },
                Expected {
                    finding: "170-anofox-statistics-correlation-constant",
                    points: expected::SPEARMAN_CONSTANT,
                },
            ],
        }
        .run_on(two_sided("spearmanr"), |p| {
            coefficient_and_pvalue(spearman(&p.inputs["x"], &p.inputs["y"], None))
        }),
        Check {
            function: "anofox_statistics::correlation::kendall",
            dataset: "kendalltau",
            expected: &[
                Expected {
                    finding: "100-anofox-statistics-kendall-p-value",
                    points: expected::KENDALL,
                },
                Expected {
                    finding: "170-anofox-statistics-correlation-constant",
                    points: expected::KENDALL_CONSTANT,
                },
            ],
        }
        .run_on(two_sided("kendalltau"), |p| {
            let variant = if p.scalar("variant") > 0.5 {
                KendallVariant::TauC
            } else {
                KendallVariant::TauB
            };
            coefficient_and_pvalue(kendall(&p.inputs["x"], &p.inputs["y"], variant))
        }),
    ];
    finish("anofox-statistics", &results);
}
