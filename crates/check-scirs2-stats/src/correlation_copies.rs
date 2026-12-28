//! The other names of the correlations in scirs2-stats, each with a computation of its own, and the rank tests on
//! samples with a value that is not a number: the same points for the release and for `scirs2_stats_fix` (the seventh
//! patch in `fixes/scirs2-stats/`).

use harness::{Dataset, Outcome, Point, workspace_root};
use scirs2_core::ndarray::{Array2, ArrayView1, ArrayView2, Axis, stack};
use scirs2_stats::ParallelCorrelationConfig;
use scirs2_stats::error::StatsResult;

use crate::more_tests::pair;
use crate::verify::{control, scalar};

type View<'a> = ArrayView1<'a, f64>;

/// The coefficients of a dataset of two-sided and one-sided tests, once for each pair of samples.
pub(crate) fn coefficients(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("a dataset");
    data.points
        .retain(|p| !p.inputs.contains_key("alternative") || p.scalar("alternative") == 0.0);
    for p in &mut data.points {
        p.mpmath.remove("pvalue");
        p.scipy.remove("pvalue");
    }
    data.header.points = data.points.len();
    data.header.outputs.retain(|o| o != "pvalue");
    data.header.grid = format!(
        "the {} points with alternative 0, without the p-value. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

fn samples(p: &Point) -> [View<'_>; 2] {
    ["x", "y"].map(|k| ArrayView1::from(p.inputs[k].as_slice()))
}

pub(crate) fn of_two<'a>(
    p: &'a Point,
    f: impl Fn(&View<'a>, &View<'a>) -> StatsResult<f64>,
) -> Outcome {
    let [x, y] = samples(p);
    scalar(f(&x, &y))
}

/// The samples as the columns of a matrix, and its correlation outside the diagonal.
pub(crate) fn of_columns(
    p: &Point,
    f: impl Fn(ArrayView2<f64>) -> StatsResult<Array2<f64>>,
) -> Outcome {
    let columns = stack(Axis(1), &samples(p)).expect("two columns");
    scalar(f(columns.view()).map(|matrix| matrix[[0, 1]]))
}

pub(crate) fn given_control(
    p: &Point,
    f: impl Fn(&View, &View, &ArrayView2<f64>) -> StatsResult<f64>,
) -> Outcome {
    let [x, y] = samples(p);
    scalar(f(&x, &y, &control(p).view()))
}

/// A configuration by which a matrix with two columns is large.
pub(crate) fn in_parts() -> ParallelCorrelationConfig {
    ParallelCorrelationConfig {
        min_parallelsize: 2,
        ..Default::default()
    }
}

pub(crate) fn test_of_two<'a>(
    p: &'a Point,
    f: impl Fn(&View<'a>, &View<'a>) -> StatsResult<(f64, f64)>,
) -> Outcome {
    let [x, y] = samples(p);
    pair(f(&x, &y))
}
