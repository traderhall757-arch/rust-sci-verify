//! `scirs2_interpolate_fix` where the datasets do not look: far outside the data with values far from zero, weights of
//! very different size, the errors, and what stays the same number as in the release. The values are mpmath's, by the
//! definitions in `reference/`.

use scirs2_core::ndarray::{Array1, Array2, arr1, arr2};
use scirs2_interpolate::bspline as release;
use scirs2_interpolate::error::InterpolateError;
use scirs2_interpolate::interpnd as release_grid;
use scirs2_interpolate::triangulation_interp::{
    ExteriorHandling, TriangulationInterpolator as ReleaseTriangles,
};
use scirs2_interpolate_fix::bivariate::RectBivariateSpline;
use scirs2_interpolate_fix::bspline::{
    BSpline, ExtrapolateMode, make_interp_bspline, make_lsq_bspline,
};
use scirs2_interpolate_fix::interp1d::pchip::{PchipExtrapolateMode, PchipInterpolator};
use scirs2_interpolate_fix::interpnd::{
    ExtrapolateMode as GridMode, InterpolationMethod, make_interp_nd,
};
use scirs2_interpolate_fix::scattered_nd::make_nearest_neighbor_interpolator;
use scirs2_interpolate_fix::spline::interp1d_scipy_with;
use scirs2_interpolate_fix::triangulation_interp::TriangulationInterpolator;

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;
const FAR: f64 = 1e12;

const X: [f64; 12] = [
    0.0, 1.0, 1.5, 3.25, 4.0, 5.5, 6.0, 7.75, 9.0, 10.0, 11.5, 12.0,
];
const Y: [f64; 12] = [
    2.5, -1.0, 0.75, 3.0, 1.25, -2.0, 0.5, 1.75, -0.25, 2.0, -1.5, 1.0,
];

/// Whether `value` is `expected`, but for `tolerance` relative to it.
#[track_caller]
fn close(value: f64, expected: f64, tolerance: f64) {
    assert!(
        (value - expected).abs() <= tolerance * expected.abs(),
        "{value:e}, not {expected:e}"
    );
}

/// The data 1e12 from zero, where the last digit is 1.2e-4: a rounded coefficient alone would cost several digits.
#[test]
fn curves_far_from_zero_and_far_outside() {
    let (x, y) = (arr1(&X), arr1(&Y) + FAR);
    for (k, queries) in [
        (
            2,
            [(-1000.0, 1000005217740.7948), (1000.0, 1000005298824.3704)],
        ),
        (
            3,
            [(-50.0, 1000000401361.5709), (100.0, 1000001854140.1157)],
        ),
        (4, [(-20.0, 1000000144553.1466), (40.0, 1000000838911.7991)]),
        (5, [(-8.0, 1000000017026.2526), (21.0, 1000000051821.3467)]),
    ] {
        let mode = ExtrapolateMode::Extrapolate;
        let curve = make_interp_bspline(&x.view(), &y.view(), k, mode).unwrap();
        for (x, expected) in queries {
            close(curve.evaluate(x).unwrap(), expected, 2.3e-16);
        }
    }
}

/// The kinds of `interp1d` that are splines, and points in any order.
#[test]
fn interp1d_is_the_spline_of_its_degree() {
    let turn = |v: [f64; 12]| Array1::from_shape_fn(12, |i| v[(5 * i + 3) % 12]);
    let (x, y) = (arr1(&X) * 0.7, arr1(&Y) * 0.7 + FAR);
    let xq = arr1(&[-1000.0, -0.5, 4.5, 13.0, 1000.0]);
    for (k, kind) in [(1, "slinear"), (2, "quadratic"), (3, "cubic")] {
        let mode = ExtrapolateMode::Extrapolate;
        let curve = make_interp_bspline(&x.view(), &y.view(), k, mode).unwrap();
        let expected = xq.mapv(|x| curve.evaluate(x).unwrap());
        let (x, y) = (turn(X) * 0.7, turn(Y) * 0.7 + FAR);
        let values = interp1d_scipy_with(&x.view(), &y.view(), kind, &xq.view()).unwrap();
        assert_eq!(values, expected, "{kind}");
    }
}

fn weights(second: f64) -> Array1<f64> {
    Array1::from_shape_fn(12, |i| if i % 3 == 1 { second } else { 1.0 })
}

fn fit(y: &Array1<f64>, w: Option<&Array1<f64>>, mode: ExtrapolateMode) -> BSpline<f64> {
    let t = arr1(&[0.0, 0.0, 0.0, 0.0, 5.0, 12.0, 12.0, 12.0, 12.0]);
    let w = w.map(|w| w.view());
    make_lsq_bspline(&arr1(&X).view(), &y.view(), &t.view(), 3, w.as_ref(), mode).unwrap()
}

#[test]
fn fits_with_weights_of_every_size() {
    let mode = ExtrapolateMode::Extrapolate;
    for (weight, inside, outside) in [
        (
            1.0,
            [0.9142782862950211, 0.655950307758127],
            [999999999903.4404, 999999998790.7747],
        ),
        (
            10.0,
            [-0.7515261833331093, 1.5420929381971402],
            [1000000002808.432, 1000000003132.9924],
        ),
        (
            1e3,
            [-0.7938130216018529, 1.5617842098128825],
            [1000000002895.3103, 1000000003317.3286],
        ),
        (
            1e8,
            [-0.7938173135477409, 1.5617861782763156],
            [1000000002895.3192, 1000000003317.3478],
        ),
        (
            1e12,
            [-0.7938173135477413, 1.5617861782763158],
            [1000000002895.3192, 1000000003317.3478],
        ),
    ] {
        let near = fit(&arr1(&Y), Some(&weights(weight)), mode);
        let far = fit(&(arr1(&Y) + FAR), Some(&weights(weight)), mode);
        for i in 0..2 {
            close(near.evaluate([2.0, 8.0][i]).unwrap(), inside[i], 2e-15);
            close(far.evaluate([-30.0, 60.0][i]).unwrap(), outside[i], 2.3e-16);
        }
    }
}

/// With weights of one size, or that are zero, the fit is the release's; twice the precision changes last digits.
#[test]
fn even_weights_leave_the_fit_as_it_is() {
    let t = arr1(&[0.0, 0.0, 0.0, 0.0, 5.0, 12.0, 12.0, 12.0, 12.0]);
    let (x, y) = (arr1(&X), arr1(&Y));
    let mode = ExtrapolateMode::Extrapolate;
    let mut some = weights(1.0);
    some[4] = 0.0;
    let mut negative = weights(1.0);
    negative[5] = -9.0;
    let differences = |w: Option<&Array1<f64>>| {
        let view = w.map(|w| w.view());
        let (x, y, t) = (x.view(), y.view(), t.view());
        let old = release::make_lsq_bspline(&x, &y, &t, 3, view.as_ref(), mode).unwrap();
        let new = fit(&arr1(&Y), w, mode);
        let queries = (0..120).map(|i| 0.1 * f64::from(i));
        queries
            .filter(|&x| old.evaluate(x).unwrap() != new.evaluate(x).unwrap())
            .count()
    };
    assert_eq!(differences(None), 0);
    for w in [weights(1.0), weights(10.0), some, negative] {
        assert_eq!(differences(Some(&w)), 0, "{w}");
    }
    assert!(differences(Some(&weights(11.0))) > 0);
    assert!(differences(Some(&weights(0.05))) > 0);
}

/// Inside the data the curves are the release's, and outside where the release does not continue them.
#[test]
fn curves_inside_are_the_same_number() {
    let (x, y) = (arr1(&X), arr1(&Y) * 1e3 + 0.1);
    for k in 0..=5 {
        let mode = ExtrapolateMode::Extrapolate;
        let old = release::make_interp_bspline(&x.view(), &y.view(), k, mode).unwrap();
        let new = make_interp_bspline(&x.view(), &y.view(), k, mode).unwrap();
        for i in 0..=120 {
            let x = 0.1 * f64::from(i);
            assert_eq!(
                old.evaluate(x).unwrap(),
                new.evaluate(x).unwrap(),
                "{k} {x}"
            );
        }
        assert!(new.evaluate(NAN).is_err());
        assert!(k == 0 || new.evaluate(INF).is_err());
        let new = make_interp_bspline(&x.view(), &y.view(), k, ExtrapolateMode::Nan).unwrap();
        assert!(new.evaluate(-1.0).unwrap().is_nan());
        let new = make_interp_bspline(&x.view(), &y.view(), k, ExtrapolateMode::Error).unwrap();
        assert!(new.evaluate(13.0).is_err());
    }
    // A piece of no length at the end of the base interval: the one before it is continued.
    let t = arr1(&[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0]);
    let c = arr1(&[1.0, 2.0, 4.0, 3.0, 3.5]);
    let mode = ExtrapolateMode::Extrapolate;
    let old = release::BSpline::new(&t.view(), &c.view(), 2, mode).unwrap();
    let new = BSpline::new(&t.view(), &c.view(), 2, mode).unwrap();
    let far = BSpline::new(&t.view(), &(&c + FAR).view(), 2, mode).unwrap();
    for x in [-50.3, -0.25, 5.0, 333.3] {
        // The release's own rounding far outside is up to 5e-15.
        let value = new.evaluate(x).unwrap();
        close(value, old.evaluate(x).unwrap(), 1e-14);
        close(far.evaluate(x).unwrap(), value + FAR, 2.3e-16);
    }
}

#[test]
fn pchip_continued_or_not() {
    let (x, y) = (arr1(&X), arr1(&Y));
    let curve = PchipInterpolator::new(&x.view(), &y.view(), true).unwrap();
    // The tangents at the ends: the slopes are -3.5 (1 + 2/3) - 3.5 (1/3) ... of Moler's formula, limited or not.
    let end = |values: &[f64], at: f64| {
        let x = Array1::from_shape_fn(values.len(), |i| X[i]);
        let curve = PchipInterpolator::new(&x.view(), &arr1(values).view(), true).unwrap();
        curve.evaluate(at).unwrap()
    };
    // Slopes -3.5 and 3.5: ((2 + 0.5) -3.5 - 3.5) / 1.5 = -8.17, within three times -3.5.
    close(end(&[2.5, -1.0, 0.75], -1.0), 2.5 + 12.25 / 1.5, 1e-15);
    // Slopes 1 and -8: (2.5 + 8) / 1.5 = 7 is more than three times 1.
    close(end(&[0.0, 1.0, -3.0], -1.0), -3.0, 1e-15);
    // Slopes 1 and 8: (2.5 - 8) / 1.5 has the other sign.
    assert_eq!(end(&[1.0, 2.0, 6.0], -1.0), 1.0);
    // Slopes 4 and 8 / 1.75, to the right: ((3.5 + 0.5) 8 / 1.75 - 1.75 4) / 2.25
    close(
        end(&[0.0, 1.0, 3.0, 11.0], 5.25),
        11.0 + 2.0 * (4.0 * 8.0 / 1.75 - 7.0) / 2.25,
        1e-15,
    );
    // One piece: a line.
    close(end(&[1.0, 3.0], 4.0), 9.0, 1e-15);

    for (x, y) in X.into_iter().zip(Y) {
        assert_eq!(curve.evaluate(x).unwrap(), y);
    }
    assert!(curve.evaluate(NAN).is_err());
    assert!(matches!(
        curve.evaluate(INF),
        Err(InterpolateError::Overflow { .. })
    ));
    let cubic = curve
        .clone()
        .with_extrapolate_mode(PchipExtrapolateMode::Polynomial);
    assert!(matches!(
        cubic.evaluate(1e200),
        Err(InterpolateError::Overflow { .. })
    ));
    let bounded = PchipInterpolator::new(&x.view(), &y.view(), false).unwrap();
    for x in [-0.1, 12.1] {
        assert!(matches!(
            bounded.evaluate(x),
            Err(InterpolateError::OutOfBounds(_))
        ));
    }
    assert_eq!(bounded.evaluate(12.0).unwrap(), 1.0);
}

/// 5 or 6 by 6 values, multiples of 1/4
fn lattice(rows: usize) -> Array2<f64> {
    Array2::from_shape_fn((rows, 6), |(i, j)| {
        #[allow(clippy::cast_precision_loss)]
        let v = ((3 * i * i + 7 * j * i + 5 * j) % 11) as f64;
        v / 4.0
    })
}

fn axes(rows: usize) -> Vec<Array1<f64>> {
    vec![
        arr1(&[0.0, 1.0, 1.5, 3.0, 4.0, 4.5][..rows]),
        arr1(&[0.0, 0.5, 2.0, 3.0, 3.5, 5.0]),
    ]
}

#[test]
fn grids_far_from_zero_and_far_outside() {
    let queries = arr2(&[[-3.0, 8.0], [9.0, -6.0], [2.0, 11.0]]);
    for (method, expected) in [
        (
            InterpolationMethod::Slinear,
            [999999999983.5, 1000000000059.75, 1000000000004.5834],
        ),
        (
            InterpolationMethod::Cubic,
            [1000000007507.8162, 999999984064.6552, 1000000000417.7119],
        ),
        (
            InterpolationMethod::Quintic,
            [1000000200367.1786, 1000004535521.7983, 1000000003685.7593],
        ),
        (
            InterpolationMethod::Pchip,
            [1000000000599.1067, 999999994694.8013, 1000000000068.9352],
        ),
    ] {
        let rows = if method == InterpolationMethod::Quintic {
            6
        } else {
            5
        };
        let mut values = lattice(rows);
        if rows == 6 {
            let first = values.row(0).to_owned();
            values.row_mut(5).assign(&first);
        }
        let values = values.into_dyn();
        let far = make_interp_nd(axes(rows), &values + FAR, method, GridMode::Extrapolate).unwrap();
        let far = far.__call__(&queries.view()).unwrap();
        for (value, expected) in far.into_iter().zip(expected) {
            close(value, expected, 4e-16);
        }
        // Inside, and where a grid is not continued, the numbers are the release's.
        let inside = Array2::from_shape_fn((40, 2), |(i, s)| {
            [0.1, 0.12][s] * f64::from(u8::try_from(i).unwrap())
        });
        for mode in [GridMode::Extrapolate, GridMode::Nan, GridMode::Error] {
            let new = make_interp_nd(axes(rows), &values + 0.1, method, mode).unwrap();
            let new = new.__call__(&inside.view()).unwrap();
            let old = release_grid::make_interp_nd(axes(rows), &values + 0.1, method, mode);
            assert_eq!(new, old.unwrap().__call__(&inside.view()).unwrap());
        }
        let outside = make_interp_nd(axes(rows), values.clone(), method, GridMode::Nan).unwrap();
        let outside = outside.__call__(&queries.view()).unwrap();
        assert!(outside.iter().all(|v| v.is_nan()));
    }
    // Far outside a line needs the differences too.
    let distant = arr2(&[[-300.0, 77.0], [2.5, 1e4]]);
    let [near, far] = [0.0, FAR].map(|shift| {
        let values = (lattice(5) + shift).into_dyn();
        let method = InterpolationMethod::Slinear;
        let f = make_interp_nd(axes(5), values, method, GridMode::Extrapolate).unwrap();
        f.__call__(&distant.view()).unwrap()
    });
    for (near, far) in near.into_iter().zip(far) {
        close(far, near + FAR, 2.3e-16);
    }
}

/// PCHIP depends on the nodes next to the cell only; the others may be of any size.
#[test]
fn grids_are_local() {
    let pchip = |values: &Array2<f64>, q: [f64; 2]| {
        let values = values.clone().into_dyn();
        let method = InterpolationMethod::Pchip;
        let f = make_interp_nd(axes(6), values, method, GridMode::Extrapolate).unwrap();
        f.__call__(&arr2(&[q]).view()).unwrap()[0]
    };
    let far = lattice(6) + FAR;
    for (q, rows, columns) in [
        ([9.0, 11.0], 3..6, 3..6),
        ([9.0, -6.0], 3..6, 0..3),
        ([-3.0, 11.0], 0..3, 3..6),
        ([2.0, 11.0], 1..5, 3..6),
    ] {
        let mut near = far.clone();
        for ((i, j), v) in near.indexed_iter_mut() {
            if !(rows.contains(&i) && columns.contains(&j)) {
                *v = 0.0;
            }
        }
        assert_eq!(pchip(&near, q), pchip(&far, q), "{q:?}");
    }
}

/// Values of very different size: the differences from the large one would lose the small ones.
#[test]
fn grids_with_values_of_every_size() {
    let line = |values: [f64; 4], method, x: f64| {
        let axis = vec![arr1(&[0.0, 1.0, 2.0, 3.0])];
        let values = arr1(&values).into_dyn();
        let f = make_interp_nd(axis, values, method, GridMode::Extrapolate).unwrap();
        f.__call__(&arr2(&[[x]]).view()).unwrap()[0]
    };
    let pchip = InterpolationMethod::Pchip;
    close(line([1e8, 1e-8, 2e-8, 4e-8], pchip, 5.0), 9e-8, 2e-15);
    close(line([1e8, 1e-8, 2e-8, 4e-8], pchip, -1.0), 2e8, 1e-15);
    // The slopes at the last two points are 0 and three times 1e-8.
    close(line([1.0, 1e8, 1e-8, 2e-8], pchip, 5.0), 2.8e-7, 2e-15);
    let cubic = InterpolationMethod::Cubic;
    close(
        line([1e10, 1e-2, 2e-2, 4e-2], cubic, 3.5),
        -3124999999.943125,
        1e-15,
    );
    close(
        line([1e10, 1e-2, 2e-2, 4e-2], cubic, -1.0),
        39999999999.98,
        1e-15,
    );
}

fn cloud() -> Array2<f64> {
    arr2(&[
        [0.0, 0.0],
        [2.0, 0.25],
        [0.25, 2.0],
        [2.5, 2.25],
        [1.0, 1.25],
        [1.75, 0.75],
    ])
}

#[test]
fn clough_tocher_gradients() {
    let z = arr1(&[1.0, -0.5, 2.0, 0.25, 1.5, -1.0]);
    let new = |points: &Array2<f64>, z: &Array1<f64>, tol, sweeps| {
        TriangulationInterpolator::clough_tocher_with_options(points, z, tol, sweeps)
    };
    let old = |points: &Array2<f64>, z: &Array1<f64>, tol, sweeps| {
        ReleaseTriangles::clough_tocher_with_options(
            points.clone(),
            z.clone(),
            ExteriorHandling::Nan,
            tol,
            sweeps,
        )
    };
    for tol in [1e-2, 1e-6, 1e-12] {
        for size in [1.0, 100.0] {
            let z = &z * size;
            let (f, g) = (
                new(&cloud(), &z, tol, 400).unwrap(),
                old(&cloud(), &z, tol, 400).unwrap(),
            );
            assert_eq!(f.sweeps, g.gradient_sweeps(), "{tol} {size}");
            assert!(new(&cloud(), &z, tol, f.sweeps).is_ok());
            let error = new(&cloud(), &z, tol, f.sweeps - 1).unwrap_err();
            assert!(error.to_string().contains("failed to converge"), "{error}");
            for (x, y) in [(0.5, 0.5), (1.5, 1.5), (1.75, 0.5), (0.5, 1.5)] {
                close(
                    f.evaluate_point(x, y),
                    g.evaluate_point(x, y).unwrap(),
                    2e-15,
                );
            }
        }
    }
    let f = new(&cloud(), &z, 1e-6, 400).unwrap();
    assert!(f.evaluate_point(-1.0, 0.0).is_nan());
    // A flat surface settles at once, but not below 0.
    let flat = arr1(&[1.5; 6]);
    assert_eq!(new(&cloud(), &flat, 1e-300, 400).unwrap().sweeps, 1);
    assert!(new(&cloud(), &flat, 0.0, 400).is_err());
    // A value that is no number, and values whose differences are too large
    for bad in [NAN, INF] {
        let mut z = z.clone();
        z[3] = bad;
        let f = new(&cloud(), &z, 1e-6, 400).unwrap();
        assert_eq!(f.sweeps, 0);
        assert!(f.evaluate_point(0.5, 0.5).is_nan());
    }
    let huge = arr1(&[1.7e308, -1.7e308, 1.7e308, 1.7e308, -1.7e308, 1.7e308]);
    let error = new(&cloud(), &huge, 1e-6, 400).unwrap_err();
    assert!(error.to_string().contains("non-finite"), "{error}");
    // The second of two equal points is no corner of a triangle.
    let twice = Array2::from_shape_fn((7, 2), |(i, k)| cloud()[[i % 6, k]]);
    let f = new(&twice, &Array1::from_shape_fn(7, |i| z[i % 6]), 1e-6, 400).unwrap();
    let g = new(&cloud(), &z, 1e-6, 400).unwrap();
    assert_eq!(f.evaluate_point(1.5, 1.5), g.evaluate_point(1.5, 1.5));
}

#[test]
fn surfaces_of_every_size() {
    let (x, y) = (arr1(&[0.0, 1.0, 1.5, 3.0, 4.0, 4.5]), axes(5).remove(1));
    let new = |z: &Array2<f64>, s: f64| {
        RectBivariateSpline::new(&x.view(), &y.view(), &z.view(), 3, 3, s)
    };
    let (xq, yq) = (arr1(&[0.25, 2.0, 4.25]), arr1(&[4.5, 1.0, 2.75]));
    let ev = |s: &RectBivariateSpline, dx, dy| s.ev(&xq.view(), &yq.view(), dx, dy).unwrap();
    let z = lattice(6);
    let huge = 2f64.powi(500);
    for smoothing in [0.0, 0.5] {
        let s = new(&z, smoothing).unwrap();
        let scaled = new(&(&z * huge), smoothing * huge * huge).unwrap();
        for (dx, dy) in [(0, 0), (1, 0), (0, 2), (2, 1), (3, 3)] {
            assert_eq!(ev(&s, dx, dy) * huge, ev(&scaled, dx, dy));
        }
        assert!((smoothing == 0.0) == (s.residual < 1e-20));
        assert_eq!(s.residual * huge * huge, scaled.residual);
    }
    // The same numbers as the release's, up to the derivatives that are constant in each cell
    let old = scirs2_interpolate::bivariate::RectBivariateSpline::new(
        &x.view(),
        &y.view(),
        &z.view(),
        None,
        3,
        3,
        Some(0.0),
    )
    .unwrap();
    for (dx, dy) in [(0, 0), (1, 0), (3, 0), (0, 3), (3, 3)] {
        let expected = old.ev(&xq.view(), &yq.view(), dx, dy).unwrap();
        assert!(expected.iter().any(|v| *v != 0.0));
        assert_eq!(ev(&new(&z, 0.0).unwrap(), dx, dy), expected);
    }
    // A constant that the values have in common costs the derivatives nothing.
    let (s, offset) = (new(&z, 0.0).unwrap(), new(&(&z + 1e12), 0.0).unwrap());
    for (dx, dy) in [(1, 0), (0, 2), (2, 1)] {
        assert_eq!(ev(&s, dx, dy), ev(&offset, dx, dy));
    }
    for (value, expected) in ev(&offset, 0, 0).into_iter().zip(ev(&s, 0, 0)) {
        close(value, expected + 1e12, 2.3e-16);
    }
    for (dx, dy) in [(4, 0), (0, 4), (4, 4)] {
        assert_eq!(ev(&s, dx, dy), Array1::<f64>::zeros(3));
    }
    // The spline goes beyond the values, and these are the largest numbers.
    assert!(matches!(
        new(&(&(&z - 1.25) * 1.4e308), 0.0),
        Err(InterpolateError::Overflow { .. })
    ));
    assert!(new(&z, -1.0).is_err());
}

#[test]
fn nearest_points_of_every_size() {
    let nearest = |points: &Array2<f64>, q: [f64; 2]| {
        let values = Array1::from_shape_fn(points.nrows(), |i| f64::from(u8::try_from(i).unwrap()));
        let f = make_nearest_neighbor_interpolator(&points.view(), &values.view());
        f.evaluate(&arr2(&[q]).view())[0]
    };
    // The squares have three or four digits, or the distances differ in the last ones.
    let points = arr2(&[[3.0, 0.0], [0.0, 2.999999999], [-3.0, 0.0]]);
    for size in [1.0, 1e-158, 1e-160, 1e-200, 1e-300, 1e160, 1e300, 5e307] {
        assert_eq!(nearest(&(&points * size), [0.0, 0.0]), 1.0, "{size:e}");
    }
    // Multiples of the smallest number
    let points = arr2(&[[2.0, 0.0], [0.0, 1.0], [-3.0, 0.0]]) * 5e-324;
    assert_eq!(nearest(&points, [0.0, 0.0]), 1.0);
    // The first of several, and a point at the query
    let points = arr2(&[[1.0, 0.0], [0.0, 1.0], [2.0, 2.0], [2.0, 2.0]]);
    for size in [1.0, 1e-310, 1e300] {
        assert_eq!(nearest(&(&points * size), [0.0, 0.0]), 0.0);
        assert_eq!(nearest(&(&points * size), [2.0 * size, 2.0 * size]), 2.0);
    }
    // Distances beyond the largest number
    let points = arr2(&[[-1.7e308, 1.7e308], [1e308, 1e308], [-1.7e308, -1.7e308]]);
    assert_eq!(nearest(&points, [1.7e308, 1.7e308]), 1.0);
    assert_eq!(nearest(&points, [-1.0, -1.7e308]), 2.0);
    let points = arr2(&[[-1.7e308, -1.7e308], [-1e308, -1.7e308]]);
    assert_eq!(nearest(&points, [1.7e308, 1.7e308]), 1.0);
    // Only the query is large
    assert_eq!(
        nearest(&arr2(&[[0.0, 1.0], [0.0, -1.0]]), [1.7e308, 1.7e308]),
        0.0
    );
    assert!(nearest(&Array2::zeros((0, 2)), [0.0, 0.0]).is_nan());
}
