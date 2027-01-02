//! The fix in `fixes/quad-rs/` (`quad_rs_fix`) on the same data as quad-rs, and what the data do not show.

use harness::{Check, Outcome, Point, finish};
use quad_rs::Integrable;
use quad_rs_fix::{Integral, Options, integrate_interval};

use crate::verify::{Integrand, Slice};

/// The settings of `verify::config`.
fn options() -> Options {
    Options {
        absolute_tolerance: 1e-10,
        relative_tolerance: 1e-10,
        max_function_evaluations: 100_000,
        minimum_segment_width: 1e-300,
        ..Options::default()
    }
}

/// As `verify::quad`.
fn quad(p: &Point) -> Outcome {
    let f = Integrand {
        kind: p.scalar("kind"),
        p: p.scalar("p"),
        q: p.scalar("q"),
    };
    match integrate_interval(f, p.scalar("a")..p.scalar("b"), options()) {
        Ok(r) => Outcome::scalar(r.integral),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// The integral over y of a `dblquad` point's integrand, as a function of x.
struct Inner<'a>(&'a Point);

impl Integrable for Inner<'_> {
    type Float = f64;
    type Input = f64;
    type Output = f64;

    /// NaN where the inner integral ends with an error.
    fn integrand(&self, x: &f64) -> f64 {
        let Inner(p) = self;
        integrate_interval(Slice(p, *x), p.scalar("c")..p.scalar("d"), options())
            .map_or(f64::NAN, |r| r.integral)
    }
}

/// As `verify::dblquad`.
fn dblquad(p: &Point) -> Outcome {
    match integrate_interval(Inner(p), p.scalar("a")..p.scalar("b"), options()) {
        Ok(r) => Outcome::scalar(r.integral),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// Every point passes, with an error below what was asked for; the tolerance is 1e-9.
#[test]
fn quad_rs_fix_matches_reference() {
    let results = [
        Check {
            function: "quad_rs_fix::integrate_interval",
            dataset: "quad",
            expected: &[],
        }
        .run(quad),
        Check {
            function: "quad_rs_fix::integrate_interval, one inside another",
            dataset: "dblquad",
            expected: &[],
        }
        .run(dblquad),
    ];
    finish("quad-rs-fix", &results);
    for result in &results {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        println!("{}: {worst:e}", result.check.dataset);
        assert!(worst <= 1e-10, "{}", result.check.dataset);
    }
}

/// Functions made of exactly rounded operations, so that every machine takes the same samples: a name, the function, the
/// range and the integral. Then, for the targets 1e-3, 1e-7 and 1e-11, the result (NaN for an error), the error estimate and the number of evaluations.
/// Those are what the patch gives; they are here so that a change of the steps, and so of the cost, is noticed.
type Case = (
    &'static str,
    fn(f64) -> f64,
    f64,
    f64,
    f64,
    [(f64, f64, usize); 3],
);

#[rustfmt::skip]
fn cases() -> Vec<Case> {
    vec![
        ("constant", |_| 3.0, 0.0, 2.0, 6.0, [
            (6.0000000000000036, 6.661338e-14, 483),
            (6.0000000000000036, 6.661338e-14, 483),
            (6.0000000000000036, 6.661338e-14, 483),
        ]),
        ("cubic", |x| x * x * x - x, -1.0, 2.0, 2.25, [
            (2.250000000000002, 3.156168e-14, 483),
            (2.250000000000002, 3.156168e-14, 483),
            (2.250000000000002, 3.156168e-14, 483),
        ]),
        ("bell", |x| 1.0 / (1.0 + x * x), -3.0, 5.0, f64::atan(3.0) + f64::atan(5.0), [
            (2.6224465393432728, 2.943676e-14, 483),
            (2.622446539343273, 2.936292e-14, 529),
            (2.6224465393432728, 2.933977e-14, 621),
        ]),
        ("bell, backwards", |x| 1.0 / (1.0 + x * x), 5.0, -3.0, -f64::atan(3.0) - f64::atan(5.0), [
            (-2.6224465393432728, 2.943761e-14, 483),
            (-2.622446539343273, 2.936377e-14, 529),
            (-2.6224465393432728, 2.934063e-14, 621),
        ]),
        ("peak", |x| 1e-4 / ((x - 0.3) * (x - 0.3) + 1e-8), 0.0, 1.0, f64::atan(3e3) + f64::atan(7e3), [
            (3.141116463126901, 7.102281e-11, 943),
            (3.141116463126904, 1.973949e-11, 1035),
            (3.1411164631269237, 1.212291e-13, 1449),
        ]),
        ("high peak", |x| 1e4 / ((x - 0.3) * (x - 0.3) + 1e-4), 0.0, 1.0, 1e6 * (f64::atan(30.0) + f64::atan(70.0)), [
            (3093986.9151241533, 9.608910e-08, 667),
            (3093986.9151241523, 4.517380e-08, 713),
            (3093986.915124153, 3.747853e-08, 943),
        ]),
        ("kink", |x| (x - 0.3).abs(), 0.0, 1.0, 0.29, [
            (0.2900000001403028, 1.857987e-09, 483),
            (0.29000000000003473, 4.578517e-13, 759),
            (0.2900000000000003, 4.260900e-15, 1081),
        ]),
        ("jump", |x| if x < 0.3 { 0.0 } else { 1.0 }, 0.0, 1.0, 0.7, [
            (0.7000003427411187, 1.492862e-06, 713),
            (0.6999999999563422, 2.374169e-10, 1311),
            (0.7000000000000034, 2.711894e-14, 1955),
        ]),
        ("root", f64::sqrt, 0.0, 1.0, 2.0 / 3.0, [
            (0.666666666812828, 4.609132e-09, 483),
            (0.6666666666667682, 3.190615e-12, 805),
            (0.6666666666666674, 9.816405e-15, 1173),
        ]),
        ("inverse root", |x| 1.0 / x.sqrt(), 0.0, 1.0, 2.0, [
            (1.9999992992313491, 6.799451e-05, 1449),
            (1.999999999914459, 8.300133e-09, 2645),
            (1.9999999999999947, 7.387397e-13, 3887),
        ]),
        ("inverse root at the end", |x| 1.0 / (1.0 - x).sqrt(), 0.0, 1.0, 2.0, [
            (1.9999992991695361, 6.799441e-05, 1449),
            (f64::NAN, f64::NAN, 0),
            (f64::NAN, f64::NAN, 0),
        ]),
        ("steep", |x| 1.0 / (x.sqrt() * x.sqrt().sqrt()), 0.0, 1.0, 4.0, [
            (3.999996463961751, 7.686745e-04, 3197),
            (3.9999999996370352, 7.890332e-08, 5635),
            (3.9999999999999667, 8.143756e-12, 8073),
        ]),
        ("half circle", |x| (1.0 - x * x).max(0.0).sqrt(), -1.0, 1.0, std::f64::consts::FRAC_PI_2, [
            (1.570796470044969, 4.517610e-06, 483),
            (1.5707963268298704, 1.102875e-09, 1219),
            (1.5707963267949003, 1.137089e-13, 2047),
        ]),
        ("teeth", |x| (16.0 * x).fract() * (1.0 - (16.0 * x).fract()), 0.0, 1.0, 1.0 / 6.0, [
            (0.16666666666666685, 1.966457e-15, 1495),
            (0.16666666666666666, 1.936442e-15, 1863),
            (0.16666666666666666, 1.936442e-15, 1863),
        ]),
        ("far away", |x| (x - 1e8).sqrt(), 1e8, 1e8 + 1.0, 2.0 / 3.0, [
            (0.6666666667987071, 2.931792e-09, 483),
            (0.6666666666534707, 1.246397e-10, 759),
            (f64::NAN, f64::NAN, 0),
        ]),
    ]
}

struct F(fn(f64) -> f64);
impl Integrable for F {
    type Float = f64;
    type Input = f64;
    type Output = f64;
    fn integrand(&self, x: &f64) -> f64 {
        (self.0)(*x)
    }
}

/// The result for a function at one tolerance, absolute and relative.
fn integral(f: fn(f64) -> f64, a: f64, b: f64, tol: f64) -> Result<Integral, String> {
    let options = Options {
        absolute_tolerance: tol,
        relative_tolerance: tol,
        ..options()
    };
    integrate_interval(F(f), a..b, options).map_err(|e| e.to_string())
}

#[test]
fn errors_and_costs_are_as_documented() {
    for (name, f, a, b, exact, rows) in cases() {
        for (tol, (value, error, evaluations)) in [1e-3, 1e-7, 1e-11].into_iter().zip(rows) {
            let Ok(result) = integral(f, a, b, tol) else {
                assert!(value.is_nan(), "{name} at {tol:e}");
                continue;
            };
            let got = result.integral;
            assert!(
                (got - exact).abs() <= tol * exact.abs().max(1.0),
                "{name} at {tol:e}: {got}"
            );
            assert!(
                (got - value).abs() <= 1e-14 * value.abs(),
                "{name} at {tol:e}: {got}"
            );
            assert!(
                (result.error / error - 1.0).abs() < 1e-3 || error < 1e-12 * value.abs(),
                "{name} at {tol:e}: {result:?}"
            );
            assert_eq!(result.evaluations, evaluations, "{name} at {tol:e}");
        }
    }
}

#[test]
fn what_cannot_be_integrated_is_an_error() {
    let error = |f, a, b, options| {
        integrate_interval(F(f), a..b, options)
            .map(|r| r.integral)
            .unwrap_err()
            .to_string()
    };
    assert_eq!(
        error(|x| x, 1.0, 1.0, options()),
        "empty integration segment"
    );
    assert!(error(|x| 1.0 / (x - 0.5), 0.0, 1.0, options()).starts_with("non-finite"));
    assert!(error(|x| 1.0 / x, 0.0, 1.0, options()).contains("smaller than minimum"));
    // Teeth without end.
    let teeth = |x: f64| (1.0 / x).fract();
    assert!(error(teeth, 1e-9, 1.0, options()).contains("maximum number"));
    let short = Options {
        minimum_segment_width: 0.3,
        ..options()
    };
    assert!(error(|x| x, 0.0, 1.0, short).contains("smaller than minimum"));
    // A third of the range is not too short, and both limits must hold at the same time.
    let halves = Options {
        minimum_segment_width: 0.5,
        window: 1,
        ..options()
    };
    assert!(integrate_interval(F(|x| x), 0.0..1.0, halves).is_ok());
}

/// The whole range takes 23 evaluations, and each of `window` splits 46.
#[test]
fn a_smooth_function_takes_one_split_for_each_look() {
    for window in [1, 2, 10] {
        let options = Options {
            window,
            ..Options::default()
        };
        let result = integrate_interval(F(|x| x * x), 0.0..1.0, options).unwrap();
        assert_eq!(result.evaluations, 23 + 46 * window);
        // Either tolerance is enough.
        let (absolute, relative) = (options.absolute_tolerance, 0.0);
        for (absolute_tolerance, relative_tolerance) in [(absolute, relative), (relative, absolute)]
        {
            let one = Options {
                absolute_tolerance,
                relative_tolerance,
                ..options
            };
            let result = integrate_interval(F(|x| x * x), 0.0..1.0, one).unwrap();
            assert_eq!(result.evaluations, 23 + 46 * window);
        }
    }
    let limit = Options {
        max_function_evaluations: 23,
        ..Options::default()
    };
    assert!(integrate_interval(F(|x| x * x), 0.0..1.0, limit).is_err());
}

/// A peak that the whole range sees and its halves do not: 1 at one node of the first 21 and 0 at all others.
#[test]
fn a_value_that_disappears_in_the_halves_is_an_error() {
    let once = |x: f64| if (x - 0.5).abs() < 1e-12 { 1.0 } else { 0.0 };
    let error = integrate_interval(F(once), 0.0..1.0, options()).unwrap_err();
    assert!(error.to_string().starts_with("refinement lost"), "{error}");
}

/// An error of 0 is below every tolerance but 0, and is neither lost nor shared between the halves.
#[test]
fn zero_has_no_error() {
    let result = integrate_interval(F(|_| 0.0), 0.0..1.0, options()).unwrap();
    assert_eq!((result.integral.to_bits(), result.error.to_bits()), (0, 0));
    let exact = Options {
        absolute_tolerance: 0.0,
        relative_tolerance: 0.0,
        ..options()
    };
    let error = integrate_interval(F(|_| 0.0), 0.0..1.0, exact).unwrap_err();
    assert!(error.to_string().contains("maximum number"), "{error}");
}
