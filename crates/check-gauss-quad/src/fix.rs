//! The fix in `fixes/gauss-quad/` (`gauss_quad_fix`) on the same data as gauss-quad, and what the data do not show.

use std::num::NonZeroU32;

use gauss_quad_fix::{Simpson, Trapezoid};
use harness::{Check, Outcome, finish};

use crate::verify::{function, sampled};

fn trapezoid(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    let steps = NonZeroU32::new(steps).expect("at least two samples");
    Outcome::scalar(Trapezoid::new(steps).integrate(a, b, f))
}

/// The crate counts pairs of steps.
fn simpson(steps: u32, a: f64, b: f64, f: &dyn Fn(f64) -> f64) -> Outcome {
    let pairs = NonZeroU32::new(steps / 2).expect("at least three samples");
    Outcome::scalar(Simpson::new(pairs).integrate(a, b, f))
}

/// Every point passes, with an error far below the tolerance of 1e-13.
#[test]
fn gauss_quad_fix_matches_reference() {
    let results = [
        Check {
            function: "gauss_quad_fix::Trapezoid::integrate",
            dataset: "trapezoid",
            expected: &[],
        }
        .run(|p| sampled(p, trapezoid)),
        Check {
            function: "gauss_quad_fix::Simpson::integrate",
            dataset: "simpson",
            expected: &[],
        }
        .run(|p| sampled(p, simpson)),
        Check {
            // Made with a whole number of steps, as a caller does.
            function: "gauss_quad_fix::Trapezoid::new",
            dataset: "trapezoid_function",
            expected: &[],
        }
        .run(|p| function(p, trapezoid)),
        Check {
            // Made with a whole number of steps, as a caller does.
            function: "gauss_quad_fix::Simpson::new",
            dataset: "simpson_function",
            expected: &[],
        }
        .run(|p| function(p, simpson)),
    ];
    finish("gauss-quad-fix", &results);
    for result in &results {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        println!(
            "{} on {}: {worst:e}",
            result.check.function, result.check.dataset
        );
        assert!(worst <= 2e-15, "{}", result.check.dataset);
    }
}

#[test]
fn rules_add_large_and_infinite_values() {
    let n = |n| NonZeroU32::new(n).unwrap();
    // The sums are above the largest double, and the integrals are not.
    for big in [1e307, 1e308, 1.7e308] {
        for integral in [
            Trapezoid::new(n(1000)).integrate(0.0, 0.5, |_| big),
            Simpson::new(n(1000)).integrate(0.0, 0.5, |_| big),
        ] {
            assert!((integral / (big / 2.0) - 1.0).abs() < 1e-15, "{integral:e}");
        }
    }
    // Large values after small ones.
    let f = |x: f64| if x < 0.5 { 1.0 } else { 1.5e308 };
    let t = Trapezoid::new(n(4)).integrate(0.0, 1.0, f);
    assert!((t / (0.625 * 1.5e308) - 1.0).abs() < 1e-15, "{t:e}");
    for value in [f64::INFINITY, f64::NEG_INFINITY] {
        let f = |x: f64| if x == 0.0 { value } else { 1.0 };
        #[allow(clippy::float_cmp)]
        {
            assert_eq!(Trapezoid::new(n(4)).integrate(0.0, 1.0, f), value);
            assert_eq!(Simpson::new(n(4)).integrate(0.0, 1.0, f), value);
        }
    }
}

/// Rounding errors that a plain sum loses, in the middle of values that cancel.
#[test]
fn a_sum_keeps_what_is_small_beside_large_values() {
    let f = |x: f64| match x {
        1.0 => 1e20,
        3.0 => -1e20,
        _ => 1.0,
    };
    let n = NonZeroU32::new(4).unwrap();
    assert!((Trapezoid::new(n).integrate(0.0, 4.0, f) - 2.0).abs() < 1e-15);
}

/// A value above the limit that changes the unit, after a sum below it.
#[test]
fn a_large_value_after_a_smaller_sum() {
    let f = |x: f64| match x {
        0.0 => 0.48 * f64::MAX,
        1.0 => 0.0,
        _ => 0.9 * f64::MAX,
    };
    let n = NonZeroU32::new(2).unwrap();
    let t = Trapezoid::new(n).integrate(0.0, 1.0, f);
    assert!((t / (0.57 * f64::MAX) - 1.0).abs() < 1e-15, "{t:e}");
}
