use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use ndarray::{Array1, arr1};
use ndarray_interp::interp1d::cubic_spline::{
    BoundaryCondition, CubicSpline, RowBoundary, SingleBoundary,
};
use ndarray_interp::interp1d::{Interp1DBuilder, Linear};

use crate::expected;

/// The end condition of a `CubicSpline` point, `left` or `right`. Codes: 0
/// not-a-knot, 1 the first and 2 the second derivative given (3 periodic, both
/// ends, is not a condition of one end).
fn end(p: &Point, side: &str) -> SingleBoundary<f64> {
    let value = p.scalar(&format!("{side}_value"));
    match code(p, side) {
        0 => SingleBoundary::NotAKnot,
        1 => SingleBoundary::FirstDeriv(value),
        _ => SingleBoundary::SecondDeriv(value),
    }
}

pub(crate) fn code(p: &Point, side: &str) -> u8 {
    // 0, 1, 2 or 3.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let code = p.scalar(side) as u8;
    code
}

/// `scipy.interpolate.CubicSpline(x, y, bc_type)(xq)`.
fn cubic_spline(p: &Point) -> Outcome {
    let boundary = if code(p, "left") == 3 {
        BoundaryCondition::Periodic
    } else {
        BoundaryCondition::Individual(Array1::from_elem(
            1,
            RowBoundary::Mixed {
                left: end(p, "left"),
                right: end(p, "right"),
            },
        ))
    };
    let spline = Interp1DBuilder::new(arr1(&p.inputs["y"]))
        .x(arr1(&p.inputs["x"]))
        .strategy(CubicSpline::new().extrapolate(true).boundary(boundary))
        .build();
    match spline.map(|s| s.interp_array(&arr1(&p.inputs["xq"]))) {
        Ok(Ok(y)) => Outcome::Value(vec![y.to_vec()]),
        Ok(Err(e)) => Outcome::Error(e.to_string()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// `scipy.interpolate.interp1d(x, y)(xq)`, kind linear.
fn linear(p: &Point) -> Outcome {
    let line = Interp1DBuilder::new(arr1(&p.inputs["y"]))
        .x(arr1(&p.inputs["x"]))
        .strategy(Linear::new().extrapolate(true))
        .build();
    match line.map(|s| s.interp_array(&arr1(&p.inputs["xq"]))) {
        Ok(Ok(y)) => Outcome::Value(vec![y.to_vec()]),
        Ok(Err(e)) => Outcome::Error(e.to_string()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The points of a `CubicSpline` dataset with three or more data points, the
/// fewest the crate takes.
pub(crate) fn spline_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("dataset");
    data.points.retain(|p| p.inputs["x"].len() > 2);
    data
}

/// The linear points of an `interp1d` dataset with x in rising order, as the
/// crate takes it.
fn linear_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("dataset");
    data.points
        .retain(|p| p.scalar("kind") == 0.0 && p.inputs["x"].is_sorted());
    data
}

#[test]
fn ndarray_interp_matches_reference() {
    let results = [
        Check {
            function: "ndarray_interp::interp1d::cubic_spline::CubicSpline",
            dataset: "cubic_spline",
            expected: &[
                Expected {
                    finding: "096-ndarray-interp-cubic-spline-not-a-knot",
                    points: expected::SPLINE_KNOT,
                },
                Expected {
                    finding: "230-ndarray-interp-cubic-spline-size",
                    points: expected::SPLINE_SIZE,
                },
            ],
        }
        .run_on(spline_points("cubic_spline"), cubic_spline),
        Check {
            function: "ndarray_interp::interp1d::cubic_spline::CubicSpline",
            dataset: "cubic_spline_extrapolate",
            expected: &[
                Expected {
                    finding: "096-ndarray-interp-cubic-spline-not-a-knot",
                    points: expected::EXTRAPOLATE_KNOT,
                },
                Expected {
                    finding: "230-ndarray-interp-cubic-spline-size",
                    points: expected::EXTRAPOLATE_SIZE,
                },
            ],
        }
        .run_on(spline_points("cubic_spline_extrapolate"), cubic_spline),
        Check {
            function: "ndarray_interp::interp1d::Linear",
            dataset: "interp1d",
            expected: &[],
        }
        .run_on(linear_points("interp1d"), linear),
        Check {
            function: "ndarray_interp::interp1d::Linear",
            dataset: "interp1d_extrapolate",
            expected: &[],
        }
        .run_on(linear_points("interp1d_extrapolate"), linear),
    ];
    finish("ndarray-interp", &results);
}
