use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::{Array1, arr1};
use scirs2_interpolate::bspline::{
    BSpline, ExtrapolateMode, make_interp_bspline, make_lsq_bspline,
};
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

/// The degree k of a point.
fn degree(p: &Point) -> usize {
    // 1 to 5.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let k = p.scalar("k") as usize;
    k
}

/// One spline in the parameter `at` for each coordinate of the data (one after the other
/// in `values`), made by `fit` and evaluated at the points `query`, joined to one output.
fn curves(
    p: &Point,
    [at, values, query]: [&str; 3],
    fit: impl Fn(&Array1<f64>, &Array1<f64>) -> InterpolateResult<BSpline<f64>>,
) -> Outcome {
    let (x, query) = (arr1(&p.inputs[at]), arr1(&p.inputs[query]));
    let mut out = Vec::new();
    for y in p.inputs[values].chunks(x.len()) {
        match fit(&x, &arr1(y)).and_then(|s| s.evaluate_array(&query.view())) {
            Ok(y) => out.extend(y),
            Err(e) => return Outcome::Error(e.to_string()),
        }
    }
    Outcome::Value(vec![out])
}

/// The least-squares spline with the inner knots `t`: the crate takes all knots, with
/// k + 1 copies of the first and of the last data point.
fn least_squares(p: &Point, names: [&str; 3]) -> Outcome {
    let (k, w) = (degree(p), arr1(&p.inputs["w"]));
    curves(p, names, |x, y| {
        let mut t = vec![x[0]; k + 1];
        t.extend(&p.inputs["t"]);
        t.extend(vec![x[x.len() - 1]; k + 1]);
        let mode = ExtrapolateMode::Extrapolate;
        make_lsq_bspline(
            &x.view(),
            &y.view(),
            &arr1(&t).view(),
            k,
            Some(&w.view()),
            mode,
        )
    })
}

/// `scipy.interpolate.LSQUnivariateSpline(x, y, t, w, k=k)(xq)`.
fn lsq_spline(p: &Point) -> Outcome {
    least_squares(p, ["x", "y", "xq"])
}

/// `scipy.interpolate.splprep(points, w, u, k=k, task=-1, t=t)`, a spline for each coordinate.
fn lsq_curve(p: &Point) -> Outcome {
    least_squares(p, ["u", "points", "uq"])
}

/// The interpolating spline: the crate's knots are FITPACK's.
fn interpolating(p: &Point, names: [&str; 3]) -> Outcome {
    curves(p, names, |x, y| {
        make_interp_bspline(
            &x.view(),
            &y.view(),
            degree(p),
            ExtrapolateMode::Extrapolate,
        )
    })
}

/// `scipy.interpolate.UnivariateSpline(x, y, w, k=k, s=0)(xq)`.
fn univariate_spline(p: &Point) -> Outcome {
    interpolating(p, ["x", "y", "xq"])
}

/// `scipy.interpolate.splprep(points, w, u, k=k, s=0)`, a spline for each coordinate.
fn curve(p: &Point) -> Outcome {
    interpolating(p, ["u", "points", "uq"])
}

/// The points of a dataset with s = 0: the crate has no FITPACK smoothing.
fn interpolation_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("dataset");
    data.points.retain(|p| p.scalar("s") == 0.0);
    data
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
        Check {
            function: "scirs2_interpolate::bspline::make_lsq_bspline",
            dataset: "lsq_spline",
            expected: &[Expected {
                finding: "232-scirs2-interpolate-lsq-weights",
                points: expected::LSQ_WEIGHTS,
            }],
        }
        .run(lsq_spline),
        Check {
            function: "scirs2_interpolate::bspline::make_lsq_bspline",
            dataset: "lsq_spline_extrapolate",
            expected: &[
                Expected {
                    finding: "231-scirs2-interpolate-interp1d-extrapolation",
                    points: expected::LSQ_EXTRAPOLATE,
                },
                Expected {
                    finding: "232-scirs2-interpolate-lsq-weights",
                    points: expected::LSQ_EXTRAPOLATE_WEIGHTS,
                },
            ],
        }
        .run(lsq_spline),
        Check {
            function: "scirs2_interpolate::bspline::make_interp_bspline",
            dataset: "univariate_spline",
            expected: &[],
        }
        .run_on(interpolation_points("univariate_spline"), univariate_spline),
        Check {
            function: "scirs2_interpolate::bspline::make_interp_bspline",
            dataset: "univariate_spline_extrapolate",
            expected: &[Expected {
                finding: "231-scirs2-interpolate-interp1d-extrapolation",
                points: expected::INTERP_EXTRAPOLATE,
            }],
        }
        .run_on(
            interpolation_points("univariate_spline_extrapolate"),
            univariate_spline,
        ),
        Check {
            function: "scirs2_interpolate::bspline::make_interp_bspline",
            dataset: "splprep",
            expected: &[],
        }
        .run_on(interpolation_points("splprep"), curve),
        Check {
            function: "scirs2_interpolate::bspline::make_lsq_bspline",
            dataset: "splprep_knots",
            expected: &[Expected {
                finding: "232-scirs2-interpolate-lsq-weights",
                points: expected::CURVE_WEIGHTS,
            }],
        }
        .run(lsq_curve),
    ];
    finish("scirs2-interpolate", &results);
}
