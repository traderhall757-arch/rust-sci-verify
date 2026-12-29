//! The fix in `fixes/scirs2-interpolate/` (`scirs2_interpolate_fix`) on the data of the functions that it changes.

use harness::{Check, Dataset, Outcome, Point, finish, workspace_root};
use scirs2_core::ndarray::arr1;
use scirs2_interpolate_fix::bivariate::RectBivariateSpline;
use scirs2_interpolate_fix::bspline::{
    BSpline, ExtrapolateMode, make_interp_bspline, make_lsq_bspline,
};
use scirs2_interpolate_fix::griddata::griddata;
use scirs2_interpolate_fix::interp1d::pchip::{PchipExtrapolateMode, PchipInterpolator};
use scirs2_interpolate_fix::interpnd::{ExtrapolateMode as GridMode, make_interp_nd};
use scirs2_interpolate_fix::scattered_nd::make_nearest_neighbor_interpolator;
use scirs2_interpolate_fix::spline::interp1d_scipy_with;
use scirs2_interpolate_fix::triangulation_interp::TriangulationInterpolator;

use crate::verify::{
    curves, grid, interpolation_points, kind, knots, outcome, scattered, table, whole,
};

const CONTINUED: ExtrapolateMode = ExtrapolateMode::Extrapolate;

fn pchip(p: &Point) -> Outcome {
    curves(p, ["x", "y", "xq"], |x, y, query| {
        let curve = PchipInterpolator::new(&x.view(), &y.view(), true)?
            .with_extrapolate_mode(PchipExtrapolateMode::Polynomial);
        query.iter().map(|&x| curve.evaluate(x)).collect()
    })
}

fn interp1d(p: &Point) -> Outcome {
    curves(p, ["x", "y", "xq"], |x, y, query| {
        interp1d_scipy_with(&x.view(), &y.view(), kind(p), &query.view())
    })
}

fn interpolating(p: &Point, names: [&str; 3]) -> Outcome {
    curves(p, names, |x, y, query| {
        let curve = make_interp_bspline(&x.view(), &y.view(), whole(p, "k"), CONTINUED)?;
        query.iter().map(|&x| curve.evaluate(x)).collect()
    })
}

fn least_squares(p: &Point, names: [&str; 3]) -> Outcome {
    let (k, w) = (whole(p, "k"), arr1(&p.inputs["w"]));
    curves(p, names, |x, y, query| {
        let t = knots(p, x);
        let (x, y, w) = (x.view(), y.view(), w.view());
        let curve = make_lsq_bspline(&x, &y, &t.view(), k, Some(&w), CONTINUED)?;
        query.iter().map(|&x| curve.evaluate(x)).collect()
    })
}

fn b_spline(p: &Point) -> Outcome {
    let (t, c) = (arr1(&p.inputs["t"]), arr1(&p.inputs["c"]));
    let curve = BSpline::new(&t.view(), &c.view(), whole(p, "k"), CONTINUED);
    outcome(curve.and_then(|f| p.inputs["xq"].iter().map(|&x| f.evaluate(x)).collect()))
}

/// The points of `bspline_extrapolate` that ask for values: the patch leaves the derivatives as they are.
fn values_outside() -> Dataset {
    let mut data = Dataset::load(&workspace_root(), "bspline_extrapolate").expect("dataset");
    data.points.retain(|p| whole(p, "nu") == 0);
    data
}

/// The number of sweeps is set high enough not to matter.
fn clough_tocher(p: &Point) -> Outcome {
    let [px, py, z] = ["px", "py", "z"].map(|name| arr1(&p.inputs[name]));
    let mut points = table(
        &[&p.inputs["px"][..], &p.inputs["py"][..]].concat(),
        px.len(),
    );
    points.swap_axes(0, 1);
    assert_eq!(points.nrows(), py.len());
    let f = TriangulationInterpolator::clough_tocher_with_options(&points, &z, 1e-14, 100_000);
    let queries = p.inputs["xq"].iter().zip(&p.inputs["yq"]);
    outcome(f.map(|f| queries.map(|(&x, &y)| f.evaluate_point(x, y)).collect()))
}

fn rect_spline(p: &Point) -> Outcome {
    let [x, y, xq, yq] = ["x", "y", "xq", "yq"].map(|name| arr1(&p.inputs[name]));
    let z = table(&p.inputs["z"], y.len());
    let [kx, ky, dx, dy] = ["kx", "ky", "dx", "dy"].map(|name| whole(p, name));
    let s = RectBivariateSpline::new(&x.view(), &y.view(), &z.view(), kx, ky, 0.0);
    outcome(s.and_then(|s| s.ev(&xq.view(), &yq.view(), dx, dy)))
}

fn interpn(p: &Point) -> Outcome {
    let (axes, values, method, points) = grid(p);
    let f = make_interp_nd(axes, values, method, GridMode::Extrapolate);
    outcome(f.and_then(|f| f.__call__(&points.view())))
}

fn nearest_nd(p: &Point) -> Outcome {
    let (points, z, queries) = scattered(p);
    let f = make_nearest_neighbor_interpolator(&points.view(), &z.view());
    outcome(Ok(f.evaluate(&queries.view())))
}

fn grid_data(p: &Point) -> Outcome {
    let (points, z, queries) = scattered(p);
    outcome(Ok(griddata(&points.view(), &z.view(), &queries.view())))
}

/// Every point is right, to a few times 1e-16.
#[test]
fn the_fix_matches_the_reference() {
    let results = [
        Check {
            function: "scirs2_interpolate_fix::interp1d::pchip::PchipInterpolator::evaluate",
            dataset: "pchip",
            expected: &[],
        }
        .run(pchip),
        Check {
            function: "scirs2_interpolate_fix::interp1d::pchip::PchipInterpolator::with_extrapolate_mode",
            dataset: "pchip_extrapolate",
            expected: &[],
        }
        .run(pchip),
        Check {
            function: "scirs2_interpolate_fix::spline::interp1d_scipy_with",
            dataset: "interp1d",
            expected: &[],
        }
        .run(interp1d),
        Check {
            function: "scirs2_interpolate_fix::spline::interp1d_scipy_with",
            dataset: "interp1d_extrapolate",
            expected: &[],
        }
        .run(interp1d),
        Check {
            function: "scirs2_interpolate_fix::bspline::make_lsq_bspline",
            dataset: "lsq_spline",
            expected: &[],
        }
        .run(|p| least_squares(p, ["x", "y", "xq"])),
        Check {
            function: "scirs2_interpolate_fix::bspline::make_lsq_bspline",
            dataset: "lsq_spline_extrapolate",
            expected: &[],
        }
        .run(|p| least_squares(p, ["x", "y", "xq"])),
        Check {
            function: "scirs2_interpolate_fix::bspline::make_interp_bspline",
            dataset: "univariate_spline",
            expected: &[],
        }
        .run_on(interpolation_points("univariate_spline"), |p| interpolating(p, ["x", "y", "xq"])),
        Check {
            function: "scirs2_interpolate_fix::bspline::make_interp_bspline",
            dataset: "univariate_spline_extrapolate",
            expected: &[],
        }
        .run_on(interpolation_points("univariate_spline_extrapolate"), |p| interpolating(p, ["x", "y", "xq"])),
        Check {
            function: "scirs2_interpolate_fix::bspline::make_interp_bspline",
            dataset: "splprep",
            expected: &[],
        }
        .run_on(interpolation_points("splprep"), |p| interpolating(p, ["u", "points", "uq"])),
        Check {
            function: "scirs2_interpolate_fix::bspline::make_lsq_bspline",
            dataset: "splprep_knots",
            expected: &[],
        }
        .run(|p| least_squares(p, ["u", "points", "uq"])),
        Check {
            function: "scirs2_interpolate_fix::bspline::BSpline::new",
            dataset: "bspline_extrapolate",
            expected: &[],
        }
        .run_on(values_outside(), b_spline),
        Check {
            function: "scirs2_interpolate_fix::triangulation_interp::TriangulationInterpolator::clough_tocher_with_options",
            dataset: "clough_tocher",
            expected: &[],
        }
        .run(clough_tocher),
        Check {
            function: "scirs2_interpolate_fix::triangulation_interp::TriangulationInterpolator::evaluate_point",
            dataset: "clough_tocher_offset",
            expected: &[],
        }
        .run(clough_tocher),
        Check {
            function: "scirs2_interpolate_fix::bivariate::RectBivariateSpline::ev",
            dataset: "rect_bivariate_spline",
            expected: &[],
        }
        .run(rect_spline),
        Check {
            function: "scirs2_interpolate_fix::interpnd::make_interp_nd",
            dataset: "interpn",
            expected: &[],
        }
        .run(interpn),
        Check {
            function: "scirs2_interpolate_fix::interpnd::RegularGridInterpolator::__call__",
            dataset: "interpn_extrapolate",
            expected: &[],
        }
        .run(interpn),
        Check {
            function: "scirs2_interpolate_fix::scattered_nd::make_nearest_neighbor_interpolator",
            dataset: "nearest_nd",
            expected: &[],
        }
        .run(nearest_nd),
        Check {
            function: "scirs2_interpolate_fix::griddata::griddata",
            dataset: "nearest_nd",
            expected: &[],
        }
        .run(grid_data),
    ];
    finish("scirs2-interpolate-fix", &results);
}
