//! The fix in `fixes/ndarray-interp/` (`ndarray_interp_fix`): on the same data as ndarray-interp, in units of any size,
//! and against ndarray-interp itself where that is right.

use harness::{Check, Outcome, Point, finish};
use ndarray::{Array1, Array2, Axis, arr1, array};
use ndarray_interp::interp1d::{Interp1DBuilder, cubic_spline as release};
use ndarray_interp_fix::cubic_spline::{
    self as fix, BoundaryCondition, CubicSpline, RowBoundary, SingleBoundary,
};

use crate::verify::{code, spline_points};

/// The end condition of a `CubicSpline` point, as in `verify.rs`.
fn end(p: &Point, side: &str) -> SingleBoundary<f64> {
    let value = p.scalar(&format!("{side}_value"));
    match code(p, side) {
        0 => SingleBoundary::NotAKnot,
        1 => SingleBoundary::FirstDeriv(value),
        _ => SingleBoundary::SecondDeriv(value),
    }
}

/// The values at the points `xq` by `strategy`.
fn evaluate(p: &Point, strategy: CubicSpline<f64, ndarray::Ix1>) -> Outcome {
    let spline = Interp1DBuilder::new(arr1(&p.inputs["y"]))
        .x(arr1(&p.inputs["x"]))
        .strategy(strategy)
        .build();
    match spline.map(|s| s.interp_array(&arr1(&p.inputs["xq"]))) {
        Ok(Ok(y)) => Outcome::Value(vec![y.to_vec()]),
        Ok(Err(e)) => Outcome::Error(e.to_string()),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

fn boundary(p: &Point) -> BoundaryCondition<f64, ndarray::Ix1> {
    if code(p, "left") == 3 {
        return BoundaryCondition::Periodic;
    }
    let (left, right) = (end(p, "left"), end(p, "right"));
    BoundaryCondition::Individual(array![RowBoundary::Mixed { left, right }])
}

/// Every point passes, with the errors documented in `ndarray_interp_fix`, rounded up; the tolerance is 1e-13.
#[test]
fn ndarray_interp_fix_matches_reference() {
    // `new` has not-a-knot ends.
    let mut plain = spline_points("cubic_spline");
    plain
        .points
        .retain(|p| code(p, "left") == 0 && code(p, "right") == 0);
    plain.header.grid = format!("the splines with not-a-knot ends. {}", plain.header.grid);
    let results = [
        Check {
            function: "ndarray_interp_fix::cubic_spline::CubicSpline::new",
            dataset: "cubic_spline",
            expected: &[],
        }
        .run_on(plain, |p| evaluate(p, CubicSpline::new())),
        Check {
            function: "ndarray_interp_fix::cubic_spline::CubicSpline::boundary",
            dataset: "cubic_spline",
            expected: &[],
        }
        .run_on(spline_points("cubic_spline"), |p| {
            evaluate(p, CubicSpline::new().boundary(boundary(p)))
        }),
        Check {
            function: "ndarray_interp_fix::cubic_spline::CubicSpline::extrapolate",
            dataset: "cubic_spline_extrapolate",
            expected: &[],
        }
        .run_on(spline_points("cubic_spline_extrapolate"), |p| {
            evaluate(
                p,
                CubicSpline::new().boundary(boundary(p)).extrapolate(true),
            )
        }),
    ];
    finish("ndarray-interp-fix", &results);
    for (result, bound) in results.iter().zip([3e-16, 3e-16, 6e-15]) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        assert!(worst <= bound, "{}: {worst:e}", result.check.function);
    }
}

/// The values of a spline at `q`, or the error, for the strategy of the release or of the fix.
macro_rules! interpolate {
    ($strategy:ident, $x:expr, $y:expr, $q:expr, $extrapolate:expr, $boundary:expr) => {
        match Interp1DBuilder::new($y.clone())
            .x($x.clone())
            .strategy(
                $strategy::CubicSpline::new()
                    .extrapolate($extrapolate)
                    .boundary($boundary),
            )
            .build()
        {
            Ok(spline) => spline.interp_array($q).map_err(|e| e.to_string()),
            Err(e) => Err(e.to_string()),
        }
    };
}

/// The conditions of a whole spline, in the types of the release or of the fix.
macro_rules! conditions {
    ($strategy:ident) => {{
        use $strategy::BoundaryCondition::{Clamped, Individual, Natural, NotAKnot, Periodic};
        use $strategy::RowBoundary as Row;
        use $strategy::SingleBoundary::{self as Single, FirstDeriv, SecondDeriv};
        let mixed = |left, right| Row::Mixed { left, right };
        [
            Natural,
            Clamped,
            Periodic,
            Individual(array![[
                Row::Natural,
                Row::Clamped,
                mixed(FirstDeriv(2.0), SecondDeriv(-3.0))
            ]]),
            Individual(array![[
                mixed(SecondDeriv(5.0), FirstDeriv(-1.0)),
                mixed(Single::NotAKnot, Single::Natural),
                mixed(Single::Clamped, SecondDeriv(0.5)),
            ]]),
            // For steps whose last two are the same the release is right here, too.
            NotAKnot,
            Individual(array![[
                Row::NotAKnot,
                mixed(Single::Natural, Single::NotAKnot),
                Row::NotAKnot
            ]]),
        ]
    }};
}

/// Three columns of values, the first and last row the same.
fn rows(n: usize) -> Array2<f64> {
    let value = |i: usize, j: usize| {
        let k = u32::try_from((i % (n - 1)) * (7 + 3 * j) + j).expect("small");
        f64::from(k * k % 23) / 4.0 - 2.0
    };
    Array2::from_shape_fn((n, 3), |(i, j)| value(i, j))
}

/// Every kind of spline as the release has it where that is right, for three and more points, several columns at a time
/// and outside the data.
#[test]
fn other_splines_are_those_of_the_release() {
    let steps = [1.0, 2.5, 0.5, 2.0, 0.75, 3.0];
    for n in 3..=8_usize {
        // The last two steps are 1.25.
        let mut x = vec![-2.0];
        for k in 0..n - 1 {
            x.push(x[k] + if k + 3 >= n { 1.25 } else { steps[k] });
        }
        let x = arr1(&x);
        let y = rows(n);
        let (first, last) = (x[0], x[n - 1]);
        let inside = Array1::linspace(first, last, 40);
        let around = Array1::linspace(
            first - 1.5 * (last - first),
            last + 2.5 * (last - first),
            41,
        );
        for kind in 0..conditions!(fix).len() {
            let new = || conditions!(fix).into_iter().nth(kind).expect("a kind");
            let old = || conditions!(release).into_iter().nth(kind).expect("a kind");
            let name = format!("{n} {kind}");
            for (q, extrapolate) in [(&inside, false), (&inside, true), (&around, true)] {
                let new = interpolate!(fix, x, y, q, extrapolate, new()).expect(&name);
                let old = interpolate!(release, x, y, q, extrapolate, old()).expect(&name);
                let size = old.iter().fold(1.0_f64, |m, v| m.max(v.abs()));
                assert!(
                    (&new - &old).iter().all(|d| d.abs() <= 1e-14 * size),
                    "{name} {extrapolate}"
                );
            }
            let outside = interpolate!(fix, x, y, &around, false, new());
            assert_eq!(outside, interpolate!(release, x, y, &around, false, old()));
            assert!(outside.is_err());
        }
    }
}

/// The errors of the release: a periodic spline whose ends differ, and conditions for another number of columns.
#[test]
fn errors_are_those_of_the_release() {
    for n in [3_u8, 4, 6] {
        let x: Array1<f64> = (0..n).map(f64::from).collect();
        let row = x.mapv(|v| v * v);
        let error = interpolate!(fix, x, row, &x, false, fix::BoundaryCondition::Periodic);
        assert!(error.is_err());
        assert_eq!(
            error,
            interpolate!(
                release,
                x,
                row,
                &x,
                false,
                release::BoundaryCondition::Periodic
            )
        );
        let y = row.insert_axis(Axis(1));
        let error = interpolate!(fix, x, y, &x, false, fix::BoundaryCondition::Periodic);
        assert!(error.is_err());
        assert_eq!(
            error,
            interpolate!(
                release,
                x,
                y,
                &x,
                false,
                release::BoundaryCondition::Periodic
            )
        );
        let shape = array![[fix::RowBoundary::Natural, fix::RowBoundary::Natural]];
        let error = interpolate!(
            fix,
            x,
            y,
            &x,
            false,
            fix::BoundaryCondition::Individual(shape)
        );
        let shape = array![[release::RowBoundary::Natural, release::RowBoundary::Natural]];
        assert!(error.is_err());
        assert_eq!(
            error,
            interpolate!(
                release,
                x,
                y,
                &x,
                false,
                release::BoundaryCondition::Individual(shape)
            )
        );
    }
}

/// `new` takes the not-a-knot condition and does not extrapolate. So does `default`.
#[test]
fn defaults_are_those_of_the_release() {
    let (x, y) = (
        array![0.0, 1.0, 3.0, 4.0, 5.0],
        array![1.0, -1.0, 2.0, 0.5, 3.0],
    );
    for strategy in [CubicSpline::new(), CubicSpline::default()] {
        let spline = Interp1DBuilder::new(y.clone())
            .x(x.clone())
            .strategy(strategy)
            .build()
            .expect("valid");
        assert!(spline.interp(5.5).is_err());
        let expected = interpolate!(
            release,
            x,
            y,
            &array![2.0],
            false,
            release::BoundaryCondition::default()
        );
        let got: f64 = spline.interp(2.0).expect("inside")[()];
        assert!((got - expected.expect("valid")[0]).abs() < 1e-14);
    }
    let natural = interpolate!(
        fix,
        x,
        y,
        &array![2.0],
        false,
        fix::BoundaryCondition::Individual(array![fix::RowBoundary::default()])
    );
    assert_eq!(
        natural,
        interpolate!(
            fix,
            x,
            y,
            &array![2.0],
            false,
            fix::BoundaryCondition::NotAKnot
        )
    );
    let side = || fix::SingleBoundary::default();
    let boundary = fix::BoundaryCondition::Individual(array![fix::RowBoundary::Mixed {
        left: side(),
        right: side()
    }]);
    assert_eq!(
        natural,
        interpolate!(fix, x, y, &array![2.0], false, boundary)
    );
}

/// Through four points the not-a-knot spline is the cubic polynomial through them, whatever the steps.
#[test]
fn four_points_give_their_polynomial() {
    let f = |x: f64| ((0.5 * x - 2.0) * x + 1.0) * x + 3.0;
    for steps in [
        [1.0, 1.0, 2.0],
        [2.0, 1.0, 1.0],
        [1.0, 1e3, 1.0],
        [30.0, 1.0, 30.0],
        [1e-3, 1.0, 7.0],
        [7.0, 1.0, 1e-3],
    ] {
        let mut x = vec![-3.0];
        for (k, step) in steps.iter().enumerate() {
            x.push(x[k] + step);
        }
        let x = arr1(&x);
        let q = Array1::linspace(x[0], x[3], 30);
        let got =
            interpolate!(fix, x, x.mapv(f), &q, true, BoundaryCondition::NotAKnot).expect("valid");
        let largest = f(x[3]).abs().max(f(x[0]).abs());
        let worst = (got - q.mapv(f))
            .iter()
            .fold(0.0_f64, |m, d| m.max(d.abs()));
        assert!(worst <= 1e-12 * largest, "{steps:?} {worst:e}");
    }
}

/// A power of two as the unit of x or y changes no digit, from 1e-301 to 1e301. The release gives another curve or NaN
/// for products of steps that are no doubles.
#[test]
fn steps_and_values_of_any_size() {
    let x = array![0.0, 1.0, 2.5, 3.0, 5.0, 5.5];
    let y = array![0.3, -1.2, 0.8, 2.5, -0.7, 0.3];
    let q = array![0.5, 2.0, 2.75, 4.0, 5.25];
    let sizes = [-1000, -700, -530, -360, 0, 340, 510, 700, 1000].map(|e| 2f64.powi(e));
    for h in sizes {
        for s in sizes {
            let (slope, bend) = (s / h, s / h / h);
            let mixed = |left, right| {
                BoundaryCondition::Individual(array![RowBoundary::Mixed { left, right }])
            };
            let mut pairs: Vec<(BoundaryCondition<f64, _>, _)> = vec![
                (BoundaryCondition::NotAKnot, BoundaryCondition::NotAKnot),
                (BoundaryCondition::Natural, BoundaryCondition::Natural),
                (BoundaryCondition::Clamped, BoundaryCondition::Clamped),
                (BoundaryCondition::Periodic, BoundaryCondition::Periodic),
            ];
            if slope.is_normal() && bend.is_normal() {
                use SingleBoundary::{FirstDeriv, SecondDeriv};
                pairs.push((
                    mixed(FirstDeriv(2.0), SecondDeriv(-3.0)),
                    mixed(FirstDeriv(2.0 * slope), SecondDeriv(-3.0 * bend)),
                ));
                pairs.push((
                    mixed(SecondDeriv(5.0), FirstDeriv(-1.0)),
                    mixed(SecondDeriv(5.0 * bend), FirstDeriv(-slope)),
                ));
            }
            for (one, scaled) in pairs {
                let expected = interpolate!(fix, x, y, &q, false, one).expect("valid") * s;
                let (x, y) = (&x * h, &y * s);
                let got = interpolate!(fix, x, y, &(&q * h), false, scaled).expect("valid");
                assert_eq!(got, expected, "{h:e} {s:e}");
            }
        }
    }
}

/// A range of x beyond the largest double, and one of a few times the smallest.
#[test]
fn ranges_at_the_limits() {
    for h in [0.5e308, 1e-307] {
        let x = array![-3.0, -1.0, 1.0, 3.0] * h;
        let y: Array1<f64> = array![0.0, 1.0, 8.0, 27.0];
        let got = interpolate!(fix, x, y, &array![0.0], false, BoundaryCondition::NotAKnot);
        assert!((got.expect("valid")[0] - 3.375).abs() < 1e-14, "{h:e}");
    }
}

/// The range of x that is the unit: not half of it where x ends at 0, and infinite values do not keep the search busy.
#[test]
fn ranges_from_and_to_zero() {
    let f = |x: f64| (x - 2.0) * x * x + 1.0;
    for x in [
        array![-4.0, -2.0, -1.0, 0.0],
        array![0.0, 1.0, 2.0, 4.0],
        array![4.0, 5.0, 7.0, 8.0],
        array![-1024.0, -1000.0, -700.0, -512.0],
    ] {
        let q = Array1::linspace(x[0], x[3], 9);
        let got =
            interpolate!(fix, x, x.mapv(f), &q, false, BoundaryCondition::NotAKnot).expect("valid");
        for (got, expected) in got.iter().zip(q.mapv(f)) {
            assert!(
                (got - expected).abs() <= 1e-12 * f(x[0]).abs().max(f(x[3]).abs()),
                "{x}"
            );
        }
    }
    let x = array![0.0, 1.0, 2.0, f64::INFINITY];
    let y = array![0.0, 1.0, 0.0, 1.0];
    let got =
        interpolate!(fix, x, y, &array![0.5], false, BoundaryCondition::Natural).expect("valid");
    assert!(got[0].is_nan());
}

/// Three points with the same value at the ends: the two cubics that have the same slopes and bends where they meet,
/// at the middle point and across the ends.
#[test]
fn periodic_through_three_points() {
    for (first, second) in [(1.0_f64, 1.0_f64), (1.0, 3.0), (5.0, 0.25), (1e-3, 2.0)] {
        let (x, y) = (array![0.0, first, first + second], array![2.0, 5.0, 2.0]);
        let (rise, fall) = (3.0 / first, -3.0 / second);
        // Hermite cubics with the slope k at all three points, the only one for which the bends agree.
        let k = (rise / first + fall / second) / (1.0 / first + 1.0 / second);
        let bend_right_of_0 = (6.0 * rise - 6.0 * k) / first;
        let bend_left_of_end = (6.0 * k - 6.0 * fall) / second;
        assert!((bend_right_of_0 - bend_left_of_end).abs() <= 1e-9 * bend_right_of_0.abs());
        let q = array![first / 2.0, first + second / 2.0, first / 4.0];
        let got = interpolate!(fix, x, y, &q, false, BoundaryCondition::Periodic).expect("valid");
        // At the middle of a step the slopes cancel; at a quarter of it they add 3/32 k first.
        let quarter = 2.0 + 3.0 * 5.0 / 32.0 + first * k * (9.0 - 3.0) / 64.0;
        for (got, expected) in got.iter().zip([3.5, 3.5, quarter]) {
            assert!(
                (got - expected).abs() <= 1e-13 * expected.abs(),
                "{first} {second}: {got} {expected}"
            );
        }
    }
}
