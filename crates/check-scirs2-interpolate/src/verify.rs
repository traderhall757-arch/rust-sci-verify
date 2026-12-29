use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::{Array1, Array2, ArrayD, IxDyn, arr1};
use scirs2_interpolate::ExtrapolateMode;
use scirs2_interpolate::bezier::BezierCurve;
use scirs2_interpolate::bivariate::RectBivariateSpline;
use scirs2_interpolate::bspline::{
    BSpline, ExtrapolateMode as SplineMode, make_interp_bspline, make_lsq_bspline,
};
use scirs2_interpolate::error::InterpolateResult;
use scirs2_interpolate::griddata::{GriddataMethod, griddata};
use scirs2_interpolate::hermite::{DerivativeSpec, HermiteSpline};
use scirs2_interpolate::interp1d::pchip::{PchipExtrapolateMode, PchipInterpolator};
use scirs2_interpolate::interpnd::{
    ExtrapolateMode as GridMode, InterpolationMethod, make_interp_nd,
};
use scirs2_interpolate::scattered_nd::make_nearest_neighbor_interpolator;
use scirs2_interpolate::scipy_complete_parity::{SciPyBoundaryCondition, SciPyCubicSpline};
use scirs2_interpolate::spline::{
    CubicSpline, Interp1dFill, SplineBoundaryCondition, interp1d_scipy, interp1d_scipy_with,
};
use scirs2_interpolate::triangulation_interp::{
    ExteriorHandling, LinearNdInterpolator, TriangulationInterpolator, TriangulationMethod,
};

use crate::expected;

pub(crate) fn outcome(y: InterpolateResult<Array1<f64>>) -> Outcome {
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

pub(crate) fn kind(p: &Point) -> &'static str {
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

/// One curve in the parameter `at` for each coordinate of the data (one after the other
/// in `values`), whose values at the points `query` `curve` gives, joined to one output.
pub(crate) fn curves(
    p: &Point,
    [at, values, query]: [&str; 3],
    curve: impl Fn(&Array1<f64>, &Array1<f64>, &Array1<f64>) -> InterpolateResult<Array1<f64>>,
) -> Outcome {
    let (x, query) = (arr1(&p.inputs[at]), arr1(&p.inputs[query]));
    let mut out = Vec::new();
    for y in p.inputs[values].chunks(x.len()) {
        match curve(&x, &arr1(y), &query) {
            Ok(y) => out.extend(y),
            Err(e) => return Outcome::Error(e.to_string()),
        }
    }
    Outcome::Value(vec![out])
}

/// The knots of a least-squares spline with the inner knots `t`: the crate takes all of them, with
/// k + 1 copies of the first and of the last data point.
pub(crate) fn knots(p: &Point, x: &Array1<f64>) -> Array1<f64> {
    let copies = whole(p, "k") + 1;
    let mut t = vec![x[0]; copies];
    t.extend(&p.inputs["t"]);
    t.extend(vec![x[x.len() - 1]; copies]);
    arr1(&t)
}

/// The least-squares spline.
fn least_squares(p: &Point, names: [&str; 3]) -> Outcome {
    let (k, w) = (whole(p, "k"), arr1(&p.inputs["w"]));
    curves(p, names, |x, y, query| {
        let t = knots(p, x);
        let (x, y, w) = (x.view(), y.view(), w.view());
        make_lsq_bspline(&x, &y, &t.view(), k, Some(&w), SplineMode::Extrapolate)?
            .evaluate_array(&query.view())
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
    curves(p, names, |x, y, query| {
        make_interp_bspline(&x.view(), &y.view(), whole(p, "k"), SplineMode::Extrapolate)?
            .evaluate_array(&query.view())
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
pub(crate) fn interpolation_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("dataset");
    data.points.retain(|p| p.scalar("s") == 0.0);
    data
}

/// The order of the derivative of a `BPoly` point, 0 to 3.
fn order(p: &Point) -> usize {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let nu = p.scalar("nu") as usize;
    nu
}

/// `scipy.interpolate.BPoly(c, [0, 1])(xq, nu)`: a Bezier curve in one dimension.
fn bezier(p: &Point) -> Outcome {
    let c = &p.inputs["c"];
    let points = Array2::from_shape_fn((c.len(), 1), |(j, _)| c[j]);
    let curve = BezierCurve::new(&points.view())
        .and_then(|c| (0..order(p)).try_fold(c, |c, _| c.derivative()));
    let y = curve.and_then(|c| c.evaluate_array(&arr1(&p.inputs["xq"]).view()));
    outcome(y.map(|y| y.column(0).to_owned()))
}

/// `scipy.interpolate.BPoly.from_derivatives(x, [[y, dy], ..])`, or with ddy.
fn hermite(p: &Point) -> InterpolateResult<HermiteSpline<f64>> {
    let [x, y, dy, ddy] = ["x", "y", "dy", "ddy"].map(|name| arr1(&p.inputs[name]));
    let (x, y, dy) = (x.view(), y.view(), dy.view());
    let mode = ExtrapolateMode::Extrapolate;
    if ddy.is_empty() {
        HermiteSpline::new(&x, &y, Some(&dy), DerivativeSpec::Direct, mode)
    } else {
        HermiteSpline::new_quintic(&x, &y, &dy, &ddy.view(), mode)
    }
}

fn hermite_values(p: &Point) -> Outcome {
    outcome(hermite(p).and_then(|s| s.evaluate(&arr1(&p.inputs["xq"]).view())))
}

fn hermite_derivative(p: &Point) -> Outcome {
    outcome(hermite(p).and_then(|s| s.derivative(order(p), &arr1(&p.inputs["xq"]).view())))
}

fn hermite_integral(p: &Point) -> Outcome {
    outcome(hermite(p).and_then(|s| {
        let limits = p.inputs["a"].iter().zip(&p.inputs["b"]);
        limits.map(|(&a, &b)| s.integrate(a, b)).collect()
    }))
}

/// `scipy.interpolate.CloughTocher2DInterpolator(points, z, tol=1e-14)(xq, yq)`. The number of
/// sweeps is set high enough not to matter: about 25 are needed.
fn clough_tocher(p: &Point) -> Outcome {
    let (px, py) = (&p.inputs["px"], &p.inputs["py"]);
    let points = Array2::from_shape_fn((px.len(), 2), |(i, k)| if k == 0 { px[i] } else { py[i] });
    let z = arr1(&p.inputs["z"]);
    let outside = ExteriorHandling::Nan;
    let f =
        TriangulationInterpolator::clough_tocher_with_options(points, z, outside, 1e-14, 100_000);
    outcome(f.and_then(|f| {
        let queries = p.inputs["xq"].iter().zip(&p.inputs["yq"]);
        queries.map(|(&x, &y)| f.evaluate_point(x, y)).collect()
    }))
}

/// A small whole number among the inputs (a degree, an order, a code, a length).
pub(crate) fn whole(p: &Point, name: &str) -> usize {
    index(p.scalar(name))
}

pub(crate) fn index(v: f64) -> usize {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let v = v as usize;
    v
}

/// `scipy.interpolate.BSpline(t, c, k)`.
fn b_spline(p: &Point) -> InterpolateResult<BSpline<f64>> {
    let (t, c) = (arr1(&p.inputs["t"]), arr1(&p.inputs["c"]));
    BSpline::new(&t.view(), &c.view(), whole(p, "k"), SplineMode::Extrapolate)
}

/// `BSpline(t, c, k)(xq, nu)`.
fn b_spline_values(p: &Point) -> Outcome {
    outcome(b_spline(p).and_then(|s| {
        let xq = &p.inputs["xq"];
        match whole(p, "nu") {
            0 => s.evaluate_array(&arr1(xq).view()),
            nu => xq.iter().map(|&q| s.derivative(q, nu)).collect(),
        }
    }))
}

/// `BSpline(t, c, k).integrate(a, b)` for each pair of limits.
fn b_spline_integral(p: &Point) -> Outcome {
    outcome(b_spline(p).and_then(|s| {
        let limits = p.inputs["a"].iter().zip(&p.inputs["b"]);
        limits.map(|(&a, &b)| s.integrate(a, b)).collect()
    }))
}

/// `scipy.interpolate.RectBivariateSpline(x, y, z, kx, ky, s=0).ev(xq, yq, dx, dy)`.
fn rect_spline(p: &Point) -> Outcome {
    let [x, y, xq, yq] = ["x", "y", "xq", "yq"].map(|name| arr1(&p.inputs[name]));
    let z = table(&p.inputs["z"], y.len());
    let [kx, ky, dx, dy] = ["kx", "ky", "dx", "dy"].map(|name| whole(p, name));
    let s = RectBivariateSpline::new(&x.view(), &y.view(), &z.view(), None, kx, ky, Some(0.0));
    outcome(s.and_then(|s| s.ev(&xq.view(), &yq.view(), dx, dy)))
}

/// Values listed row by row as a table.
pub(crate) fn table(values: &[f64], columns: usize) -> Array2<f64> {
    Array2::from_shape_vec((values.len() / columns, columns), values.to_vec()).expect("whole rows")
}

/// The axes, the values at the nodes, the method and the points of an `interpn` point.
pub(crate) type Grid = (
    Vec<Array1<f64>>,
    ArrayD<f64>,
    InterpolationMethod,
    Array2<f64>,
);

pub(crate) fn grid(p: &Point) -> Grid {
    let method = [
        InterpolationMethod::Linear,
        InterpolationMethod::Nearest,
        InterpolationMethod::Slinear,
        InterpolationMethod::Cubic,
        InterpolationMethod::Quintic,
        InterpolationMethod::Pchip,
    ][whole(p, "method")];
    let shape: Vec<usize> = p.inputs["shape"].iter().map(|&n| index(n)).collect();
    let mut rest = p.inputs["axes"].as_slice();
    let mut axes = Vec::new();
    for &n in &shape {
        let (axis, after) = rest.split_at(n);
        axes.push(arr1(axis));
        rest = after;
    }
    let points = table(&p.inputs["points"], shape.len());
    let values = ArrayD::from_shape_vec(IxDyn(&shape), p.inputs["values"].clone());
    (axes, values.expect("one value a node"), method, points)
}

/// `scipy.interpolate.interpn(axes, values, points, method, bounds_error=False,
/// fill_value=None)`.
fn interpn(p: &Point) -> Outcome {
    let (axes, values, method, points) = grid(p);
    let f = make_interp_nd(axes, values, method, GridMode::Extrapolate);
    outcome(f.and_then(|f| f.__call__(&points.view())))
}

/// The points and the queries of a scattered dataset, one in each row, and the values.
pub(crate) fn scattered(p: &Point) -> (Array2<f64>, Array1<f64>, Array2<f64>) {
    let [points, queries] = ["points", "queries"].map(|v| table(&p.inputs[v], whole(p, "dim")));
    (points, arr1(&p.inputs["z"]), queries)
}

/// `scipy.interpolate.LinearNDInterpolator(points, z)(queries)`.
fn linear_nd(p: &Point) -> Outcome {
    let (points, z, queries) = scattered(p);
    outcome(
        LinearNdInterpolator::new(&points.view(), &z, None)
            .and_then(|f| f.evaluate(&queries.view())),
    )
}

/// The same on the crate's type for two dimensions.
fn linear_2d(p: &Point) -> Outcome {
    let (points, z, queries) = scattered(p);
    let f = TriangulationInterpolator::new(points, z, TriangulationMethod::Linear);
    outcome(f.and_then(|f| f.evaluate(&queries)))
}

/// `scipy.interpolate.NearestNDInterpolator(points, z)(queries)`.
fn nearest_nd(p: &Point) -> Outcome {
    let (points, z, queries) = scattered(p);
    let f = make_nearest_neighbor_interpolator(points, z);
    outcome(f.and_then(|f| f.evaluate(&queries.view())))
}

/// `scipy.interpolate.griddata(points, z, queries, method)`.
fn grid_data(p: &Point, method: GriddataMethod) -> Outcome {
    let (points, z, queries) = scattered(p);
    outcome(griddata(
        &points.view(),
        &z.view(),
        &queries.view(),
        method,
        None,
        Some(1),
    ))
}

/// The points of a scattered dataset in two dimensions.
fn flat_points(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).expect("dataset");
    data.points.retain(|p| whole(p, "dim") == 2);
    data
}

/// The points of `bpoly` on the single interval [0, 1], the range of a Bezier curve.
fn bezier_points() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "bpoly").expect("dataset");
    data.points.retain(|p| p.inputs["x"] == [0.0, 1.0]);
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
        Check {
            function: "scirs2_interpolate::bezier::BezierCurve",
            dataset: "bpoly",
            expected: &[],
        }
        .run_on(bezier_points(), bezier),
        Check {
            function: "scirs2_interpolate::hermite::HermiteSpline::evaluate",
            dataset: "bpoly_hermite",
            expected: &[],
        }
        .run(hermite_values),
        Check {
            function: "scirs2_interpolate::hermite::HermiteSpline::evaluate",
            dataset: "bpoly_hermite_extrapolate",
            expected: &[],
        }
        .run(hermite_values),
        Check {
            function: "scirs2_interpolate::hermite::HermiteSpline::derivative",
            dataset: "bpoly_hermite_derivative",
            expected: &[],
        }
        .run(hermite_derivative),
        Check {
            function: "scirs2_interpolate::hermite::HermiteSpline::integrate",
            dataset: "bpoly_hermite_integral",
            expected: &[],
        }
        .run(hermite_integral),
        Check {
            function: "scirs2_interpolate::triangulation_interp::TriangulationInterpolator",
            dataset: "clough_tocher",
            expected: &[Expected {
                finding: "235-scirs2-interpolate-clough-tocher-size",
                points: expected::CLOUGH_TOCHER,
            }],
        }
        .run(clough_tocher),
        Check {
            function: "scirs2_interpolate::triangulation_interp::TriangulationInterpolator",
            dataset: "clough_tocher_offset",
            expected: &[Expected {
                finding: "130-scirs2-interpolate-clough-tocher-offset",
                points: expected::CLOUGH_TOCHER_OFFSET,
            }],
        }
        .run(clough_tocher),
        Check {
            function: "scirs2_interpolate::bspline::BSpline",
            dataset: "bspline",
            expected: &[],
        }
        .run(b_spline_values),
        Check {
            function: "scirs2_interpolate::bspline::BSpline",
            dataset: "bspline_extrapolate",
            expected: &[],
        }
        .run(b_spline_values),
        Check {
            function: "scirs2_interpolate::bspline::BSpline::integrate",
            dataset: "bspline_integral",
            expected: &[],
        }
        .run(b_spline_integral),
        Check {
            function: "scirs2_interpolate::bivariate::RectBivariateSpline",
            dataset: "rect_bivariate_spline",
            expected: &[
                Expected {
                    finding: "243-scirs2-interpolate-rect-spline-huge-values",
                    points: expected::RECT_BIVARIATE_SPLINE_HUGE,
                },
                Expected {
                    finding: "244-scirs2-interpolate-rect-spline-derivatives",
                    points: expected::RECT_BIVARIATE_SPLINE_OFFSET,
                },
            ],
        }
        .run(rect_spline),
        Check {
            function: "scirs2_interpolate::interpnd::make_interp_nd",
            dataset: "interpn",
            expected: &[],
        }
        .run(interpn),
        Check {
            function: "scirs2_interpolate::interpnd::make_interp_nd",
            dataset: "interpn_extrapolate",
            expected: &[
                Expected {
                    finding: "231-scirs2-interpolate-interp1d-extrapolation",
                    points: expected::INTERPN_EXTRAPOLATE,
                },
                Expected {
                    finding: "111-scirs2-interpolate-pchip-extrapolation",
                    points: expected::INTERPN_EXTRAPOLATE_PCHIP,
                },
            ],
        }
        .run(interpn),
        Check {
            function: "scirs2_interpolate::triangulation_interp::LinearNdInterpolator",
            dataset: "linear_nd",
            expected: &[],
        }
        .run(linear_nd),
        Check {
            function: "scirs2_interpolate::triangulation_interp::TriangulationInterpolator",
            dataset: "linear_nd",
            expected: &[],
        }
        .run_on(flat_points("linear_nd"), linear_2d),
        Check {
            function: "scirs2_interpolate::griddata::griddata",
            dataset: "linear_nd",
            expected: &[],
        }
        .run(|p| grid_data(p, GriddataMethod::Linear)),
        Check {
            function: "scirs2_interpolate::triangulation_interp::LinearNdInterpolator",
            dataset: "linear_nd_offset",
            expected: &[],
        }
        .run(linear_nd),
        Check {
            function: "scirs2_interpolate::triangulation_interp::TriangulationInterpolator",
            dataset: "linear_nd_offset",
            expected: &[],
        }
        .run_on(flat_points("linear_nd_offset"), linear_2d),
        Check {
            function: "scirs2_interpolate::griddata::griddata",
            dataset: "linear_nd_offset",
            expected: &[],
        }
        .run(|p| grid_data(p, GriddataMethod::Linear)),
        Check {
            function: "scirs2_interpolate::scattered_nd::make_nearest_neighbor_interpolator",
            dataset: "nearest_nd",
            expected: &[Expected {
                finding: "245-scirs2-interpolate-nearest-huge-distances",
                points: expected::NEAREST_ND,
            }],
        }
        .run(nearest_nd),
        Check {
            function: "scirs2_interpolate::griddata::griddata",
            dataset: "nearest_nd",
            expected: &[Expected {
                finding: "245-scirs2-interpolate-nearest-huge-distances",
                points: expected::NEAREST_ND,
            }],
        }
        .run(|p| grid_data(p, GriddataMethod::Nearest)),
    ];
    finish("scirs2-interpolate", &results);
}
