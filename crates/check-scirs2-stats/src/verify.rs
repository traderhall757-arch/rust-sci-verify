use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::ArrayView1;
use scirs2_stats::distributions::{Beta, ChiSquare, Gamma, Normal, StudentT};
use scirs2_stats::error::StatsResult;
use scirs2_stats::spectral_density::{Window, periodogram};
use scirs2_stats::{kendalltau, linregress, pearsonr, skew, spearmanr};

use crate::expected;

/// The dataset's window codes, in the order of its header
/// (`reference/rsv_reference/functions.py`, `_PSD_WINDOWS`): the crate's
/// windows are the symmetric ones (`2 pi t / (n - 1)`), as in the dataset,
/// and its Tukey window has alpha 0.5.
const WINDOWS: [Window; 6] = [
    Window::Rectangular,
    Window::Hann,
    Window::Hamming,
    Window::Blackman,
    Window::Bartlett,
    Window::Tukey,
];

/// `scipy.signal.periodogram(x, window=w, detrend, scaling='density')` on the
/// crate's `periodogram(x, window, detrend)`, which has fs = 1 and removes the
/// mean when `detrend` is true.
fn density(p: &Point) -> Outcome {
    // The window code is a small whole number (checked by the generator).
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let window = WINDOWS[p.scalar("window") as usize];
    let x = ArrayView1::from(p.inputs["x"].as_slice());
    match periodogram(&x, window, p.scalar("detrend") > 0.5) {
        Ok(r) => Outcome::Value(vec![r.frequencies.to_vec(), r.psd.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A density value, or the constructor's error.
fn scalar(r: StatsResult<f64>) -> Outcome {
    match r {
        Ok(v) => Outcome::scalar(v),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The coefficient and p-value of a correlation test, or its error.
fn correlation(r: StatsResult<(f64, f64)>) -> Outcome {
    match r {
        Ok((c, pvalue)) => Outcome::Value(vec![vec![c], vec![pvalue]]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn samples(p: &Point) -> [ArrayView1<'_, f64>; 2] {
    ["x", "y"].map(|k| ArrayView1::from(p.inputs[k].as_slice()))
}

/// The datasets' alternative code as the crate's name for it.
fn alternative(p: &Point) -> &'static str {
    match p.scalar("alternative") {
        a if a < 0.0 => "less",
        a if a > 0.0 => "greater",
        _ => "two-sided",
    }
}

/// The dataset without `intercept_stderr`, which the crate does not return.
fn without_intercept_stderr() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "linregress").unwrap_or_else(|e| panic!("{e}"));
    data.header.outputs.retain(|o| o != "intercept_stderr");
    data.header.grid = format!(
        "all points, without the output intercept_stderr, which the crate does not return. {}",
        data.header.grid
    );
    data
}

/// The biased skewness on one thread.
fn skewness(p: &Point) -> Outcome {
    scalar(skew(
        &ArrayView1::from(p.inputs["x"].as_slice()),
        true,
        None,
    ))
}

#[test]
fn scirs2_stats_matches_reference() {
    let results = [
        Check {
            function: "scirs2_stats::spectral_density::periodogram",
            dataset: "periodogram",
            expected: &[Expected {
                finding: "128-scirs2-stats-periodogram-odd-length",
                points: expected::PERIODOGRAM,
            }],
        }
        .run(density),
        Check {
            function: "scirs2_stats::distributions::Normal::pdf",
            dataset: "norm_pdf",
            expected: &[],
        }
        .run(|p| scalar(Normal::new(0.0, 1.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::StudentT::pdf",
            dataset: "t_pdf",
            expected: &[Expected {
                finding: "165-scirs2-stats-student-t-pdf",
                points: expected::T_PDF,
            }],
        }
        .run(|p| scalar(StudentT::new(p.scalar("df"), 0.0, 1.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[Expected {
                finding: "168-scirs2-stats-gamma-pdf-subnormal",
                points: expected::GAMMA_PDF,
            }],
        }
        .run(|p| scalar(Gamma::new(p.scalar("a"), 1.0, 0.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::ChiSquare::pdf",
            dataset: "chi2_pdf",
            expected: &[Expected {
                finding: "166-scirs2-stats-chi-square-pdf",
                points: expected::CHI2_PDF,
            }],
        }
        .run(|p| scalar(ChiSquare::new(p.scalar("df"), 0.0, 1.0).map(|d| d.pdf(p.scalar("x"))))),
        Check {
            function: "scirs2_stats::distributions::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[Expected {
                finding: "167-scirs2-stats-beta-pdf",
                points: expected::BETA_PDF,
            }],
        }
        .run(|p| {
            let d = Beta::new(p.scalar("a"), p.scalar("b"), 0.0, 1.0);
            scalar(d.map(|d| d.pdf(p.scalar("x"))))
        }),
        Check {
            function: "scirs2_stats::pearsonr",
            dataset: "pearsonr",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::PEARSON_SIDE,
                },
                Expected {
                    finding: "173-scirs2-stats-correlation-p-value-near-one",
                    points: expected::PEARSON_LINE,
                },
                Expected {
                    finding: "174-scirs2-stats-pearsonr-scale",
                    points: expected::PEARSON_SCALE,
                },
            ],
        }
        .run(|p| {
            let [x, y] = samples(p);
            correlation(pearsonr(&x, &y, alternative(p)))
        }),
        Check {
            function: "scirs2_stats::pearsonr",
            dataset: "pearsonr_near",
            expected: &[Expected {
                finding: "173-scirs2-stats-correlation-p-value-near-one",
                points: expected::PEARSON_NEAR,
            }],
        }
        .run(|p| {
            let [x, y] = samples(p);
            scalar(pearsonr(&x, &y, "two-sided").map(|(_, pvalue)| pvalue))
        }),
        Check {
            function: "scirs2_stats::spearmanr",
            dataset: "spearmanr",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::SPEARMAN_SIDE,
                },
                Expected {
                    finding: "173-scirs2-stats-correlation-p-value-near-one",
                    points: expected::SPEARMAN_SWAPPED,
                },
            ],
        }
        .run(|p| {
            let [x, y] = samples(p);
            correlation(spearmanr(&x, &y, alternative(p)))
        }),
        Check {
            function: "scirs2_stats::kendalltau",
            dataset: "kendalltau",
            expected: &[
                Expected {
                    finding: "171-scirs2-stats-correlation-p-value-one",
                    points: expected::KENDALL_SIDE,
                },
                Expected {
                    finding: "172-scirs2-stats-kendalltau-ties",
                    points: expected::KENDALL_TIES,
                },
            ],
        }
        .run(|p| {
            let [x, y] = samples(p);
            let variant = if p.scalar("variant") > 0.5 { "c" } else { "b" };
            correlation(kendalltau(&x, &y, variant, alternative(p)))
        }),
        Check {
            function: "scirs2_stats::linregress",
            dataset: "linregress",
            expected: &[
                Expected {
                    finding: "177-scirs2-stats-linregress-size",
                    points: expected::LINREGRESS_SIZE,
                },
                Expected {
                    finding: "178-scirs2-stats-linregress-near-line",
                    points: expected::LINREGRESS_LINE,
                },
            ],
        }
        .run_on(without_intercept_stderr(), |p| {
            let [x, y] = samples(p);
            match linregress(&x, &y) {
                Ok((slope, intercept, r, pvalue, stderr)) => Outcome::Value(
                    [slope, intercept, r, pvalue, stderr]
                        .map(|v| vec![v])
                        .to_vec(),
                ),
                Err(e) => Outcome::Error(e.to_string()),
            }
        }),
        Check {
            function: "scirs2_stats::skew",
            dataset: "skew",
            expected: &[
                Expected {
                    finding: "179-scirs2-stats-skew",
                    points: expected::SKEW_SIZE,
                },
                Expected {
                    finding: "179-scirs2-stats-skew",
                    points: expected::SKEW_CONSTANT,
                },
            ],
        }
        .run(skewness),
        Check {
            function: "scirs2_stats::skew",
            dataset: "skew_offset",
            expected: &[Expected {
                finding: "179-scirs2-stats-skew",
                points: expected::SKEW_OFFSET,
            }],
        }
        .run(skewness),
    ];
    finish("scirs2-stats", &results);
}
