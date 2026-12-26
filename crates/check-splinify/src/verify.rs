use harness::{Check, Dataset, Expected, Outcome, Point, finish_outside, workspace_root};
use splinify::{ParameterSplineCurveFit, SplineCurveFit};

use crate::expected;

/// Which of splinify's fits a point asks for.
#[derive(Clone, Copy)]
enum Fit {
    /// Through the data points.
    Interpolating,
    /// Within this root mean square of the data.
    Smoothing(f64),
    /// Least squares on knots at the multiples of this step.
    Cardinal(f64),
}

/// SciPy's `s`, the sum of the squared residuals, as splinify's root mean square.
fn smoothing(p: &Point, x: &str) -> Fit {
    let s = p.scalar("s");
    if s == 0.0 {
        return Fit::Interpolating;
    }
    #[allow(clippy::cast_precision_loss)]
    let m = p.inputs[x].len() as f64;
    Fit::Smoothing((s / m).sqrt())
}

/// The steps of the points whose inner knots are the multiples of one step.
const STEPS: [f64; 9] = [0.1, 0.25, 0.4, 0.5, 2.0, 2e-160, 2e-100, 2e100, 2e160];

/// The step whose multiples strictly inside the range of `x` are the inner knots `t`:
/// what splinify's `cardinal_spline` documents, and the only knots that it takes.
fn step(p: &Point, x: &str) -> Option<f64> {
    let (x, t) = (&p.inputs[x], &p.inputs["t"]);
    let (first, last) = (x[0], x[x.len() - 1]);
    STEPS.into_iter().find(|dt| {
        let near = 1e-9 * dt;
        let before = (first / dt).floor();
        let multiples = (0..=t.len() + 1).map(|j| {
            #[allow(clippy::cast_precision_loss)]
            let j = j as f64;
            (before + j) * dt
        });
        // One more than there are knots would show that a multiple is missing in `t`.
        let inside: Vec<f64> = multiples
            .filter(|&m| m > first + near && m < last - near)
            .collect();
        inside.len() == t.len() && inside.iter().zip(t).all(|(a, b)| (a - b).abs() < near)
    })
}

fn cardinal(p: &Point, x: &str) -> Fit {
    Fit::Cardinal(step(p, x).expect("a dataset filtered by `step`"))
}

/// The error with its number: most of Dierckx's have no text of their own.
fn outcome(y: splinify::Result<Vec<f64>>) -> Outcome {
    match y {
        Ok(y) => Outcome::Value(vec![y]),
        Err(e) => Outcome::Error(format!("{e:?}: {e}")),
    }
}

/// `SplineCurveFit::<K>`, y as a function of x, at the points `query`.
fn function_of_degree<const K: usize>(
    [x, y, w, query]: [&[f64]; 4],
    fit: Fit,
) -> splinify::Result<Vec<f64>> {
    let data = SplineCurveFit::<K>::new(x.to_vec(), y.to_vec()).set_weights(w.to_vec())?;
    let spline = match fit {
        Fit::Interpolating => data.interpolating_spline(),
        Fit::Smoothing(rms) => data.smoothing_spline(rms),
        Fit::Cardinal(dt) => data.cardinal_spline(dt),
    }?;
    // `evaluate` wants increasing points and the datasets' are not, so one at a time.
    let values = query.iter().map(|&q| spline.evaluate(&[q]));
    Ok(values.collect::<Result<Vec<_>, _>>()?.concat())
}

/// One `SplineCurveFit` for each coordinate of the data (one after the other in `y`).
fn function(p: &Point, [x, y, query]: [&str; 3], fit: Fit) -> Outcome {
    let (x, query) = (&p.inputs[x], &p.inputs[query]);
    let mut out = Vec::new();
    for y in p.inputs[y].chunks(x.len()) {
        let data = [x, y, &p.inputs["w"], query];
        let values = match degree(p) {
            1 => function_of_degree::<1>(data, fit),
            2 => function_of_degree::<2>(data, fit),
            3 => function_of_degree::<3>(data, fit),
            4 => function_of_degree::<4>(data, fit),
            5 => function_of_degree::<5>(data, fit),
            k => panic!("degree {k}"),
        };
        match values {
            Ok(values) => out.extend(values),
            Err(e) => return outcome(Err(e)),
        }
    }
    outcome(Ok(out))
}

/// `ParameterSplineCurveFit::<K, N>`, a curve in N dimensions, at the parameters `query`.
fn curve_of_degree<const K: usize, const N: usize>(
    p: &Point,
    query: &str,
    fit: Fit,
) -> splinify::Result<Vec<f64>> {
    let (u, points) = (&p.inputs["u"], &p.inputs["points"]);
    // The dataset lists the points by coordinate, splinify point by point.
    let m = u.len();
    let by_point = (0..m).flat_map(|i| (0..N).map(move |d| points[d * m + i]));
    let data = ParameterSplineCurveFit::<K, N>::new(u.clone(), by_point.collect())?
        .weights(p.inputs["w"].clone())?;
    let spline = match fit {
        Fit::Interpolating => data.interpolating_spline(),
        Fit::Smoothing(rms) => data.smoothing_spline(rms),
        Fit::Cardinal(dt) => data.cardinal_spline(dt),
    }?;
    let values = p.inputs[query].iter().map(|&q| spline.evaluate(&[q]));
    let values = values.collect::<Result<Vec<_>, _>>()?;
    let by_coordinate = (0..N).flat_map(|d| values.iter().map(move |v| v[d]));
    Ok(by_coordinate.collect())
}

fn curve(p: &Point, query: &str, fit: Fit) -> Outcome {
    let dimensions = p.inputs["points"].len() / p.inputs["u"].len();
    outcome(match (degree(p), dimensions) {
        (1, 2) => curve_of_degree::<1, 2>(p, query, fit),
        (3, 2) => curve_of_degree::<3, 2>(p, query, fit),
        (5, 2) => curve_of_degree::<5, 2>(p, query, fit),
        (1, 3) => curve_of_degree::<1, 3>(p, query, fit),
        (3, 3) => curve_of_degree::<3, 3>(p, query, fit),
        (5, 3) => curve_of_degree::<5, 3>(p, query, fit),
        (k, n) => panic!("degree {k} in {n} dimensions"),
    })
}

fn degree(p: &Point) -> usize {
    // 1 to 5.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k = p.scalar("k") as usize;
    k
}

/// The points of a dataset that splinify's interface can express; the rest is not
/// counted against it (`docs/gap-map.md`, "Part 125").
fn points(name: &str, keep: impl Fn(&Point) -> bool) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("dataset");
    data.points.retain(keep);
    data
}

/// splinify documents that x must increase; SciPy also takes repeated x where s > 0.
fn increasing(p: &Point) -> bool {
    p.inputs["x"].windows(2).all(|x| x[0] < x[1])
}

/// splinify's curves have degree 1, 3 or 5.
fn odd(p: &Point) -> bool {
    degree(p) % 2 == 1
}

#[test]
fn splinify_matches_reference() {
    let results = [
        Check {
            function: "splinify::SplineCurveFit",
            dataset: "univariate_spline",
            expected: &[Expected {
                finding: "233-splinify-linear-spline-storage",
                points: expected::LINEAR,
            }],
        }
        .run_on(points("univariate_spline", increasing), |p| {
            function(p, ["x", "y", "xq"], smoothing(p, "x"))
        }),
        Check {
            function: "splinify::SplineCurveFit::smoothing_spline",
            dataset: "univariate_spline_smooth",
            expected: &[Expected {
                finding: "233-splinify-linear-spline-storage",
                points: expected::LINEAR_SMOOTH,
            }],
        }
        .run(|p| function(p, ["x", "y", "x"], smoothing(p, "x"))),
        Check {
            function: "splinify::SplineCurveFit::cardinal_spline",
            dataset: "lsq_spline",
            expected: &[Expected {
                finding: "138-splinify-cardinal-spline",
                points: expected::STEPS_FROM_ZERO,
            }],
        }
        .run_on(points("lsq_spline", |p| step(p, "x").is_some()), |p| {
            function(p, ["x", "y", "xq"], cardinal(p, "x"))
        }),
        Check {
            function: "splinify::SplineCurveFit::cardinal_spline",
            dataset: "splprep_knots",
            expected: &[Expected {
                finding: "138-splinify-cardinal-spline",
                points: expected::STEPS,
            }],
        }
        .run_on(points("splprep_knots", |p| step(p, "u").is_some()), |p| {
            function(p, ["u", "points", "uq"], cardinal(p, "u"))
        }),
        Check {
            function: "splinify::ParameterSplineCurveFit",
            dataset: "splprep",
            expected: &[],
        }
        .run_on(points("splprep", odd), |p| {
            curve(p, "uq", smoothing(p, "u"))
        }),
        Check {
            function: "splinify::ParameterSplineCurveFit::smoothing_spline",
            dataset: "splprep_smooth",
            expected: &[],
        }
        .run_on(points("splprep_smooth", odd), |p| {
            curve(p, "u", smoothing(p, "u"))
        }),
        Check {
            function: "splinify::ParameterSplineCurveFit::cardinal_spline",
            dataset: "splprep_knots",
            expected: &[Expected {
                finding: "138-splinify-cardinal-spline",
                points: expected::STEPS,
            }],
        }
        .run_on(points("splprep_knots", |p| step(p, "u").is_some()), |p| {
            curve(p, "uq", cardinal(p, "u"))
        }),
    ];
    finish_outside("crates/check-splinify", "splinify", &results);
}
