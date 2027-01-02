//! The fix in `fixes/numeris/` (`numeris_fix`) on the same data as numeris, and what the data do not show.

use std::cell::Cell;

use harness::{Check, FunctionResult, Outcome, Point, finish};
use integrands::one_variable;
use numeris::quad::QuadError;
use numeris_fix::adaptive_simpson;

use crate::verify::{function, sampled};

fn quad(p: &Point) -> Outcome {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    let f = |x: f64| one_variable(kind, s, t, x);
    match adaptive_simpson(f, p.scalar("a"), p.scalar("b"), 1e-10) {
        Ok(y) => Outcome::scalar(y),
        Err(e) => Outcome::Error(format!("{e:?}")),
    }
}

fn trapezoid(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    Outcome::scalar(numeris_fix::trapezoid(f, a, b, steps as usize))
}

fn simpson(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    Outcome::scalar(numeris_fix::simpson(f, a, b, steps as usize))
}

fn worst(result: &FunctionResult) -> f64 {
    let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
    println!(
        "{} on {}: {worst:e}",
        result.check.function, result.check.dataset
    );
    worst
}

/// Every point passes. `adaptive_simpson` is asked for 1e-10, and its tolerance is 1e-9; that of the rules is 1e-13.
#[test]
fn numeris_fix_matches_reference() {
    let results = [
        Check {
            function: "numeris_fix::adaptive_simpson",
            dataset: "quad",
            expected: &[],
        }
        .run(quad),
        Check {
            function: "numeris_fix::trapezoid",
            dataset: "trapezoid",
            expected: &[],
        }
        .run(|p| sampled(p, trapezoid)),
        Check {
            function: "numeris_fix::simpson",
            dataset: "simpson",
            expected: &[],
        }
        .run(|p| sampled(p, simpson)),
        Check {
            function: "numeris_fix::trapezoid",
            dataset: "trapezoid_function",
            expected: &[],
        }
        .run(|p| function(p, trapezoid)),
        Check {
            function: "numeris_fix::simpson",
            dataset: "simpson_function",
            expected: &[],
        }
        .run(|p| function(p, simpson)),
    ];
    finish("numeris-fix", &results);
    assert!(worst(&results[0]) <= 1e-10);
    for result in &results[1..] {
        assert!(worst(result) <= 2e-15, "{}", result.check.dataset);
    }
}

/// The result and the number of evaluations.
fn counted(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> (Result<f64, QuadError>, usize) {
    let evaluations = Cell::new(0);
    let counting = |x: f64| {
        evaluations.set(evaluations.get() + 1);
        f(x)
    };
    (adaptive_simpson(counting, a, b, tol), evaluations.get())
}

/// Functions made of exactly rounded operations, so that every machine takes the same samples: a name, the function, the
/// range and the integral. Then, for the targets 1e-3, 1e-7 and 1e-11, the result (NaN for an error) and the number of evaluations.
/// Those are what the patch gives; they are here so that a change of the steps, and so of the cost, is noticed.
type Case = (
    &'static str,
    fn(f64) -> f64,
    f64,
    f64,
    f64,
    [(f64, usize); 3],
);

#[rustfmt::skip]
fn cases() -> Vec<Case> {
    vec![
        ("constant", |_| 3.0, 0.0, 2.0, 6.0, [
            (6.0, 11),
            (6.0, 11),
            (6.0, 11),
        ]),
        ("cubic", |x| x * x * x - x, -1.0, 2.0, 2.25, [
            (2.25, 11),
            (2.25, 11),
            (2.25, 11),
        ]),
        ("bell", |x| 1.0 / (1.0 + x * x), -3.0, 5.0, f64::atan(3.0) + f64::atan(5.0), [
            (2.6224604856382294, 47),
            (2.6224465392245584, 396),
            (2.62244653934327, 3367),
        ]),
        ("bell, backwards", |x| 1.0 / (1.0 + x * x), 5.0, -3.0, -f64::atan(3.0) - f64::atan(5.0), [
            (-2.622453707016269, 67),
            (-2.622446539588201, 434),
            (-2.62244653934327, 4426),
        ]),
        ("peak", |x| 1e-4 / ((x - 0.3) * (x - 0.3) + 1e-8), 0.0, 1.0, f64::atan(3e3) + f64::atan(7e3), [
            (3.1410606933405565, 243),
            (3.141116463495673, 1610),
            (3.1411164631269317, 16376),
        ]),
        ("high peak", |x| 1e4 / ((x - 0.3) * (x - 0.3) + 1e-4), 0.0, 1.0, 1e6 * (f64::atan(30.0) + f64::atan(70.0)), [
            (3093986.9151252154, 3075),
            (3093986.9151241495, 32451),
            (3093986.9151241495, 87001),
        ]),
        ("kink", |x| (x - 0.3).abs(), 0.0, 1.0, 0.29, [
            (0.2900179718915286, 21),
            (0.2900000131044092, 51),
            (0.28999999999965403, 87),
        ]),
        ("jump", |x| if x < 0.3 { 0.0 } else { 1.0 }, 0.0, 1.0, 0.7, [
            (0.699980950278075, 51),
            (0.6999999996367815, 117),
            (0.6999999999989379, 176),
        ]),
        ("root", f64::sqrt, 0.0, 1.0, 2.0 / 3.0, [
            (0.6665735166248149, 32),
            (0.6666666578867363, 156),
            (0.6666666666659467, 1313),
        ]),
        ("inverse root", |x| 1.0 / x.sqrt(), 0.0, 1.0, 2.0, [
            (1.9994901624650594, 111),
            (1.999999985666969, 828),
            (1.9999999999996814, 7927),
        ]),
        ("inverse root at the end", |x| 1.0 / (1.0 - x).sqrt(), 0.0, 1.0, 2.0, [
            (1.9997750490206265, 132),
            (1.9999999603447274, 857),
            (f64::NAN, 7401),
        ]),
        ("steep", |x| 1.0 / (x.sqrt() * x.sqrt().sqrt()), 0.0, 1.0, 4.0, [
            (3.999301125180658, 277),
            (3.9999999860742124, 2083),
            (3.9999999999999756, 22136),
        ]),
        ("half circle", |x| (1.0 - x * x).max(0.0).sqrt(), -1.0, 1.0, std::f64::consts::FRAC_PI_2, [
            (1.5705672552727605, 56),
            (1.5707963064123431, 379),
            (1.5707963267937917, 3390),
        ]),
        ("teeth", |x| (16.0 * x).fract() * (1.0 - (16.0 * x).fract()), 0.0, 1.0, 1.0 / 6.0, [
            (0.16679094547528, 349),
            (0.16666667102569688, 858),
            (0.16666666666730742, 1366),
        ]),
        ("far away", |x| (x - 1e8).sqrt(), 1e8, 1e8 + 1.0, 2.0 / 3.0, [
            (0.666573517709223, 32),
            (0.6666666574574203, 143),
            (f64::NAN, 316),
        ]),
    ]
}

#[test]
fn errors_and_costs_are_as_documented() {
    for (name, f, a, b, exact, rows) in cases() {
        for (tol, (value, evaluations)) in [1e-3, 1e-7, 1e-11].into_iter().zip(rows) {
            let (result, count) = counted(&f, a, b, tol);
            assert_eq!(count, evaluations, "{name} at {tol:e}");
            let Ok(got) = result else {
                assert!(value.is_nan(), "{name} at {tol:e}");
                continue;
            };
            assert!(
                (got - exact).abs() <= tol + 4e-15 * exact.abs(),
                "{name} at {tol:e}: {got}"
            );
            assert!(
                (got - value).abs() <= 1e-14 * value.abs(),
                "{name} at {tol:e}: {got}"
            );
        }
    }
}

#[test]
fn what_cannot_be_integrated_is_an_error() {
    for tol in [0.0, -1e-3, f64::NAN] {
        assert_eq!(
            adaptive_simpson(|x: f64| x, 0.0, 1.0, tol),
            Err(QuadError::InvalidInput)
        );
    }
    assert_eq!(adaptive_simpson(|x: f64| x, 2.0, 2.0, 1e-3), Ok(0.0));
    let too_deep = Err(QuadError::MaxDepthExceeded);
    // No integral: poles inside and at an end, and a value that is no number.
    let pole = counted(&|x| 1.0 / (x - 0.3), 0.0, 1.0, 1e-6);
    assert_eq!(pole.0, too_deep);
    assert!(pole.1 < 10_000, "{}", pole.1);
    assert_eq!(adaptive_simpson(|x: f64| 1.0 / x, 0.0, 1.0, 1e-6), too_deep);
    assert_eq!(
        adaptive_simpson(|x: f64| if x > 0.9 { f64::NAN } else { x }, 0.0, 1.0, 1e-6),
        too_deep
    );
    // A new wave between any two samples: the limit of half a million pieces.
    let endless = counted(&|x| (1e12 * x).fract(), 0.0, 1.0, 1e-9);
    assert_eq!(endless.0, too_deep);
    assert!((1_000_000..1_600_000).contains(&endless.1), "{}", endless.1);
}

/// Rounding sets a limit, in proportion to the values: no error there, but no endless work either.
#[test]
fn a_tolerance_below_the_rounding_errors_is_met_as_well_as_possible() {
    for scale in [1.0, 1e10, 1e200] {
        let f = |x: f64| scale * (1.0 + x * x);
        let (result, evaluations) = counted(&f, 0.0, 3.0, 1e-20);
        let result = result.unwrap();
        assert!((result / scale - 12.0).abs() < 1e-14, "{result:e}");
        assert!(evaluations < 100_000, "{evaluations}");
    }
    // The ends of the widest range, whose sum and whose difference overflow.
    let wide = adaptive_simpson(|x: f64| 1e-300 * (x / 1e308), 0.0, 1.7e308, 1.0).unwrap();
    assert!((wide / (0.5 * 1.7 * 1.7e8) - 1.0).abs() < 1e-9, "{wide:e}");
    let single = adaptive_simpson(|x: f32| x.sqrt(), 0.0, 1.0, 1e-4).unwrap();
    assert!((single - 2.0 / 3.0).abs() < 1e-4, "{single}");
}

#[test]
#[allow(clippy::float_cmp)] // Infinities are compared exactly.
fn rules_add_large_and_infinite_values() {
    // The sums are above the largest double, and the integrals are not.
    for big in [1e307, 1e308, 1.7e308] {
        let t = numeris_fix::trapezoid(|_: f64| big, 0.0, 0.5, 1000);
        let s = numeris_fix::simpson(|_: f64| big, 0.0, 0.5, 1000);
        assert!((t / (big / 2.0) - 1.0).abs() < 1e-15, "{t:e}");
        assert!((s / (big / 2.0) - 1.0).abs() < 1e-15, "{s:e}");
    }
    // Large values after small ones, whose sum and whose rounding errors change the unit too.
    let f = |x: f64| if x < 0.5 { 1.0 } else { 1.5e308 };
    let t = numeris_fix::trapezoid(f, 0.0, 1.0, 4);
    assert!((t / (0.625 * 1.5e308) - 1.0).abs() < 1e-15, "{t:e}");
    let f = |x: f64| if x == 0.0 { f64::INFINITY } else { 1.0 };
    assert_eq!(numeris_fix::trapezoid(f, 0.0, 1.0, 4), f64::INFINITY);
    assert_eq!(numeris_fix::simpson(f, 0.0, 1.0, 4), f64::INFINITY);
    assert_eq!(
        numeris_fix::trapezoid(|x: f64| -f(x), 0.0, 1.0, 4),
        f64::NEG_INFINITY
    );
}

#[test]
#[should_panic(expected = "n must be > 0")]
fn a_trapezoid_needs_a_step() {
    numeris_fix::trapezoid(|x: f64| x, 0.0, 1.0, 0);
}

#[test]
#[should_panic(expected = "n must be even and > 0")]
fn simpson_needs_a_step() {
    numeris_fix::simpson(|x: f64| x, 0.0, 1.0, 0);
}

#[test]
#[should_panic(expected = "n must be even and > 0")]
fn simpson_needs_pairs_of_steps() {
    numeris_fix::simpson(|x: f64| x, 0.0, 1.0, 3);
}

/// What a sum keeps beside itself: the smaller of two numbers that differ by more than all digits, also where the sum
/// changes its unit.
#[test]
fn rules_keep_what_a_sum_rounds_off() {
    let f = |x: f64| match x {
        0.0 => 0.2,
        1.0 => 2e20,
        _ => -1e20,
    };
    let small = numeris_fix::trapezoid(f, 0.0, 1.0, 2);
    assert!((small - 0.05).abs() < 1e-16, "{small:e}");
    let t = numeris_fix::trapezoid(|x: f64| 1e306 * (1.0 + x / 3.0), 0.0, 1.0, 1000);
    assert!((t / (1e306 * 7.0 / 6.0) - 1.0).abs() < 1e-15, "{t:e}");
    // The first value above 0 is above the largest double with its weight of 4.
    let inside = |x: f64| if x > 0.0 && x < 1.0 { 1e308 } else { 0.0 };
    let s = numeris_fix::simpson(inside, 0.0, 1.0, 4);
    assert!((s / (1e308 / 1.2) - 1.0).abs() < 1e-15, "{s:e}");
}
