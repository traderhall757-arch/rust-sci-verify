use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::{Array1, arr1};
use scirs2_interpolate::error::InterpolateResult;
use scirs2_interpolate::interp1d::pchip::{PchipExtrapolateMode, PchipInterpolator};
use scirs2_interpolate::scipy_complete_parity::{SciPyBoundaryCondition, SciPyCubicSpline};
use scirs2_interpolate::spline::{
    CubicSpline, Interp1dFill, SplineBoundaryCondition, interp1d_scipy, interp1d_scipy_with,
};

use crate::expected;

fn outcome(y: InterpolateResult<Array1<f64>>) -> Outcome {
    match y {
        Ok(y) => Outcome::Value(vec![y.to_vec()]),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The type of the condition at one end (`left` or `right`): 0 not-a-knot, 1 first,
/// 2 second derivative given, 3 periodic.
fn code(p: &Point, side: &str) -> u8 {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let code = p.scalar(side) as u8;
    code
}

/// The spline of a `CubicSpline` point, whose ends have conditions of one type.
fn spline(p: &Point) -> InterpolateResult<CubicSpline<f64>> {
    let (left, right) = (p.scalar("left_value"), p.scalar("right_value"));
    let ends = match code(p, "left") {
        0 => SplineBoundaryCondition::NotAKnot,
        1 => SplineBoundaryCondition::Clamped(left, right),
        2 => SplineBoundaryCondition::SecondDerivative(left, right),
        _ => SplineBoundaryCondition::Periodic,
    };
    CubicSpline::with_boundary_condition(
        &arr1(&p.inputs["x"]).view(),
        &arr1(&p.inputs["y"]).view(),
        ends,
    )
}

/// `scipy.interpolate.CubicSpline(x, y, bc_type)(xq)` within the data.
fn cubic_spline(p: &Point) -> Outcome {
    outcome(spline(p).and_then(|s| s.evaluate_array(&arr1(&p.inputs["xq"]).view())))
}

/// The same with `nu`, a derivative.
fn derivative(p: &Point) -> Outcome {
    // 1, 2 or 3.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let nu = p.scalar("nu") as usize;
    outcome(spline(p).and_then(|s| {
        let y = p.inputs["xq"].iter().map(|&q| s.derivative_n(q, nu));
        y.collect::<Result<Array1<f64>, _>>()
    }))
}

/// `CubicSpline(x, y, bc_type).integrate(a, b)` for each pair of limits.
fn integral(p: &Point) -> Outcome {
    outcome(spline(p).and_then(|s| {
        let limits = p.inputs["a"].iter().zip(&p.inputs["b"]);
        limits.map(|(&a, &b)| s.integrate(a, b)).collect()
    }))
}

/// `CubicSpline(x, y, bc_type)(xq)` outside the data: the crate's `CubicSpline`
/// evaluates inside only and names this type for SciPy's extrapolation.
fn extrapolated_spline(p: &Point) -> Outcome {
    let (left, right) = (p.scalar("left_value"), p.scalar("right_value"));
    let ends = match code(p, "left") {
        0 => SciPyBoundaryCondition::NotAKnot,
        1 => SciPyBoundaryCondition::Clamped(left, right),
        2 => SciPyBoundaryCondition::SecondDerivative(left, right),
        _ => SciPyBoundaryCondition::Periodic,
    };
    let (x, y) = (arr1(&p.inputs["x"]), arr1(&p.inputs["y"]));
    let spline = SciPyCubicSpline::new(&x.view(), &y.view(), None, Some(ends), None);
    outcome(spline.and_then(|s| s.__call__(&arr1(&p.inputs["xq"]).view(), None, None)))
}

/// `scipy.interpolate.PchipInterpolator(x, y)(xq)`.
fn pchip(p: &Point) -> Outcome {
    let (x, y) = (arr1(&p.inputs["x"]), arr1(&p.inputs["y"]));
    let curve = PchipInterpolator::new(&x.view(), &y.view(), true)
        .map(|c| c.with_extrapolate_mode(PchipExtrapolateMode::Polynomial));
    outcome(curve.and_then(|c| c.evaluate_array(&arr1(&p.inputs["xq"]).view())))
}

/// The dataset's codes for the kinds of `interp1d`, in the order of its header.
const KINDS: [&str; 9] = [
    "linear",
    "nearest",
    "nearest-up",
    "zero",
    "slinear",
    "quadratic",
    "cubic",
    "previous",
    "next",
];

fn kind(p: &Point) -> &'static str {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    KINDS[p.scalar("kind") as usize]
}

/// `scipy.interpolate.interp1d(x, y, kind)(xq)`.
fn interp1d(p: &Point) -> Outcome {
    let (x, y) = (arr1(&p.inputs["x"]), arr1(&p.inputs["y"]));
    let f = interp1d_scipy(&x.view(), &y.view(), kind(p), true, None);
    outcome(f.and_then(|f| f(&arr1(&p.inputs["xq"]).view())))
}

/// `scipy.interpolate.interp1d(x, y, kind, fill_value="extrapolate")(xq)`.
fn extrapolated_interp1d(p: &Point) -> Outcome {
    let (x, y) = (arr1(&p.inputs["x"]), arr1(&p.inputs["y"]));
    let fill = Interp1dFill::Extrapolate;
    let f = interp1d_scipy_with(&x.view(), &y.view(), kind(p), None, fill, false);
    outcome(f.and_then(|f| f(&arr1(&p.inputs["xq"]).view())))
}

/// The points of a `CubicSpline` dataset whose ends have conditions of one type:
/// the crate takes no mixed pairs.
fn spline_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("dataset");
    data.points.retain(|p| code(p, "left") == code(p, "right"));
    data
}

#[test]
fn scirs2_interpolate_matches_reference() {
    let results = [
        Check {
            function: "scirs2_interpolate::spline::CubicSpline::evaluate_array",
            dataset: "cubic_spline",
            expected: &[],
        }
        .run_on(spline_points("cubic_spline"), cubic_spline),
        Check {
            function: "scirs2_interpolate::spline::CubicSpline::derivative_n",
            dataset: "cubic_spline_derivative",
            expected: &[],
        }
        .run_on(spline_points("cubic_spline_derivative"), derivative),
        Check {
            function: "scirs2_interpolate::spline::CubicSpline::integrate",
            dataset: "cubic_spline_integral",
            expected: &[],
        }
        .run_on(spline_points("cubic_spline_integral"), integral),
        Check {
            function: "scirs2_interpolate::scipy_complete_parity::SciPyCubicSpline",
            dataset: "cubic_spline_extrapolate",
            expected: &[],
        }
        .run_on(
            spline_points("cubic_spline_extrapolate"),
            extrapolated_spline,
        ),
        Check {
            function: "scirs2_interpolate::interp1d::PchipInterpolator",
            dataset: "pchip",
            expected: &[],
        }
        .run(pchip),
        Check {
            function: "scirs2_interpolate::interp1d::PchipInterpolator",
            dataset: "pchip_extrapolate",
            expected: &[Expected {
                finding: "111-scirs2-interpolate-pchip-extrapolation",
                points: expected::PCHIP_EXTRAPOLATE,
            }],
        }
        .run(pchip),
        Check {
            function: "scirs2_interpolate::spline::interp1d_scipy",
            dataset: "interp1d",
            expected: &[],
        }
        .run(interp1d),
        Check {
            function: "scirs2_interpolate::spline::interp1d_scipy_with",
            dataset: "interp1d_extrapolate",
            expected: &[Expected {
                finding: "231-scirs2-interpolate-interp1d-extrapolation",
                points: expected::INTERP1D_EXTRAPOLATE,
            }],
        }
        .run(extrapolated_interp1d),
    ];
    finish("scirs2-interpolate", &results);
}
