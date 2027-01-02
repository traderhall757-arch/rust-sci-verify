//! The fix in `fixes/quadrature/` (`quadrature_fix`) on the same data as quadrature, and what the data do not show.

use harness::{Check, Outcome, Point, finish};
use integrands::one_variable;
use quadrature_fix::double_exponential::integrate;

/// As `verify::quad`, asked for an absolute 1e-10.
fn quad(p: &Point) -> Outcome {
    let (kind, s, t) = (p.scalar("kind"), p.scalar("p"), p.scalar("q"));
    let f = |x: f64| one_variable(kind, s, t, x);
    Outcome::scalar(integrate(f, p.scalar("a"), p.scalar("b"), 1e-10).integral)
}

/// Every point passes, with an error below what was asked for; the tolerance is 1e-9.
#[test]
fn quadrature_fix_matches_reference() {
    let results = [Check {
        function: "quadrature_fix::double_exponential::integrate",
        dataset: "quad",
        expected: &[],
    }
    .run(quad)];
    finish("quadrature-fix", &results);
    let worst = results[0]
        .points
        .iter()
        .map(|p| p.error)
        .fold(0.0, f64::max);
    println!("{worst:e}");
    assert!(worst <= 1e-10);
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
    [(f64, f64, u32); 3],
);

#[rustfmt::skip]
#[allow(clippy::approx_constant)] // Results, not constants.
fn cases() -> Vec<Case> {
    vec![
        ("constant", |_| 3.0, 0.0, 2.0, 6.0, [
            (6.0, 1.477875e-07, 59),
            (6.0, 1.688155e-19, 111),
            (6.0, 1.688155e-19, 111),
        ]),
        ("cubic", |x| x * x * x - x, -1.0, 2.0, 2.25, [
            (2.2500000000000004, 6.002381e-04, 49),
            (2.25, 4.159304e-14, 96),
            (2.25, 4.159304e-14, 96),
        ]),
        ("bell", |x| 1.0 / (1.0 + x * x), -3.0, 5.0, f64::atan(3.0) + f64::atan(5.0), [
            (2.622446539343269, 1.024044e-04, 204),
            (2.62244653934327, 8.630452e-11, 357),
            (2.62244653934327, 2.905754e-12, 562),
        ]),
        ("bell, backwards", |x| 1.0 / (1.0 + x * x), 5.0, -3.0, -f64::atan(3.0) - f64::atan(5.0), [
            (-2.6224465393432683, 1.024044e-04, 204),
            (-2.6224465393432705, 8.630552e-11, 357),
            (-2.6224465393432714, 2.906753e-12, 562),
        ]),
        ("peak", |x| 1e-4 / ((x - 0.3) * (x - 0.3) + 1e-8), 0.0, 1.0, f64::atan(3e3) + f64::atan(7e3), [
            (3.1411164631268984, 7.142381e-05, 1299),
            (3.1411164631269157, 3.323376e-08, 1833),
            (3.1411164631269157, 7.269088e-12, 1983),
        ]),
        ("high peak", |x| 1e4 / ((x - 0.3) * (x - 0.3) + 1e-4), 0.0, 1.0, 1e6 * (f64::atan(30.0) + f64::atan(70.0)), [
            (3093986.915124149, 4.370843e-05, 979),
            (3093986.9151241495, 4.772121e-08, 1381),
            (3093986.9151241495, 3.872050e-09, 1581),
        ]),
        ("kink", |x| (x - 0.3).abs(), 0.0, 1.0, 0.29, [
            (0.2900217128283116, 6.018323e-05, 279),
            (0.2900000053009836, 2.183449e-08, 871),
            (0.2900000000012944, 9.840811e-12, 1692),
        ]),
        ("jump", |x| if x < 0.3 { 0.0 } else { 1.0 }, 0.0, 1.0, 0.7, [
            (0.7000896090499302, 8.240749e-04, 449),
            (0.6999999945306976, 6.753918e-08, 1347),
            (0.7000000000003337, 4.272629e-12, 2434),
        ]),
        ("root", f64::sqrt, 0.0, 1.0, 2.0 / 3.0, [
            (0.6666666666666665, 1.125083e-07, 58),
            (0.6666666666666665, 3.500569e-19, 108),
            (0.6666666666666665, 3.500569e-19, 108),
        ]),
        ("inverse root", |x| 1.0 / x.sqrt(), 0.0, 1.0, 2.0, [
            (2.0, 8.795088e-10, 64),
            (2.0, 8.795088e-10, 64),
            (2.0, 4.902272e-22, 122),
        ]),
        ("inverse root at the end", |x| 1.0 / (1.0 - x).sqrt(), 0.0, 1.0, 2.0, [
            (1.9999999898443162, 3.119464e-07, 59),
            (1.9999999904041306, 6.476601e-08, 523),
            (1.9999999903766514, 1.161667e-07, 31128),
        ]),
        ("steep", |x| 1.0 / (x.sqrt() * x.sqrt().sqrt()), 0.0, 1.0, 4.0, [
            (4.0, 2.325474e-10, 70),
            (4.0, 2.325474e-10, 70),
            (3.9999999999999996, 4.440893e-16, 134),
        ]),
        ("half circle", |x| (1.0 - x * x).max(0.0).sqrt(), -1.0, 1.0, std::f64::consts::FRAC_PI_2, [
            (1.5707963267948966, 3.874311e-06, 51),
            (1.5707963267948966, 3.417152e-17, 101),
            (1.5707963267948966, 3.417152e-17, 101),
        ]),
        ("teeth", |x| (16.0 * x).fract() * (1.0 - (16.0 * x).fract()), 0.0, 1.0, 1.0 / 6.0, [
            (0.16666666666666666, 9.574806e-06, 1520),
            (0.16666666666666666, 6.495249e-16, 2224),
            (0.16666666666666666, 6.495249e-16, 2224),
        ]),
        ("far away", |x| (x - 1e8).sqrt(), 1e8, 1e8 + 1.0, 2.0 / 3.0, [
            (0.666666666654408, 1.138300e-07, 39),
            (0.6666666668523736, 2.417575e-10, 79),
            (0.6666666666711405, 4.694259e-11, 31195),
        ]),
    ]
}

#[test]
fn errors_and_costs_are_as_documented() {
    for (name, f, a, b, exact, rows) in cases() {
        for (tol, (value, error, evaluations)) in [1e-3, 1e-7, 1e-11].into_iter().zip(rows) {
            let result = integrate(f, a, b, tol);
            let got = result.integral;
            // The rounded distances from 1 in (1 - x)^-0.5 leave more than 1e-11, which the estimate says.
            let allowed = result.error_estimate.max(4e-15 * exact.abs());
            assert!(
                (got - exact).abs() <= allowed,
                "{name} at {tol:e}: {result:?}"
            );
            assert!(
                (got - value).abs() <= 1e-14 * value.abs(),
                "{name} at {tol:e}: {got}"
            );
            assert!(
                (result.error_estimate / error - 1.0).abs() < 1e-3 || error < 1e-14 * value.abs(),
                "{name} at {tol:e}: {result:?}"
            );
            assert_eq!(
                result.num_function_evaluations, evaluations,
                "{name} at {tol:e}"
            );
        }
    }
}

#[test]
#[allow(clippy::float_cmp)] // Exact results, and one exact place.
fn values_that_are_no_numbers_do_not_count() {
    // None at all: no result to rely on.
    let none = integrate(|_| f64::NAN, 0.0, 1.0, 1e-6);
    assert_eq!(none.integral, 0.0);
    assert_eq!(none.error_estimate, f64::INFINITY);
    assert!(
        none.num_function_evaluations < 200_000,
        "{}",
        none.num_function_evaluations
    );
    // One place in the middle.
    let f = |x: f64| if x == 0.5 { f64::INFINITY } else { x * x };
    let one = integrate(f, 0.0, 1.0, 1e-6);
    assert!(
        (one.integral - 1.0 / 3.0).abs() <= one.error_estimate,
        "{one:?}"
    );
    // Nothing to add, and an empty range.
    for (f, b) in [((|_| 0.0) as fn(f64) -> f64, 1.0), (|x| x, 0.0)] {
        let zero = integrate(f, 0.0, b, 1e-6);
        assert_eq!((zero.integral, zero.error_estimate), (0.0, 0.0));
    }
}

#[test]
fn a_target_out_of_reach_ends_with_the_error_in_the_estimate() {
    // No integral: 1/x, and a pole inside.
    for f in [|x: f64| 1.0 / x, |x: f64| 1.0 / (x - 0.3).abs()] {
        let result = integrate(f, 0.0, 1.0, 1e-6);
        assert!(result.error_estimate > 1e-6, "{result:?}");
        assert!(result.num_function_evaluations < 200_000, "{result:?}");
    }
    // More teeth than 200 parts can hold.
    let result = integrate(|x| (1.0 / x).fract(), 0.0, 1.0, 1e-9);
    assert!(result.error_estimate > 1e-9, "{result:?}");
    assert!((20_000..200_000).contains(&result.num_function_evaluations));
}

/// A target below the rounding errors, and the widest and the narrowest ranges.
#[test]
fn ranges_and_values_of_any_size() {
    for (scale, b) in [(1.0, 1.0), (1e200, 1.0), (1e-200, 1.0), (1.0, 1e-300)] {
        let result = integrate(|x| scale * (x / b).sqrt(), 0.0, b, 0.0);
        let exact = scale * b * 2.0 / 3.0;
        assert!((result.integral / exact - 1.0).abs() < 4e-15, "{result:?}");
        assert!(result.num_function_evaluations < 1_000, "{result:?}");
    }
    let wide = integrate(|x| 1e-308 * (1.0 + x / 1.7e308), -1.7e308, 1.7e308, 1e-10);
    assert!((wide.integral - 3.4).abs() < 1e-10, "{wide:?}");
    // Two doubles apart there is nothing to split.
    let next = 1.0 + 2.0 * f64::EPSILON;
    let narrow = integrate(|x| if x > 1.0 { 1e30 } else { 0.0 }, 1.0, next, 1e-10);
    assert!(narrow.num_function_evaluations < 2_000, "{narrow:?}");
}

/// The last level is the last one also where its change is small. Its step cannot be halved, so the next level would not
/// end, which the test notices by its time.
#[test]
fn the_last_level_ends_the_rule() {
    let (sender, receiver) = std::sync::mpsc::channel();
    std::thread::spawn(move || sender.send(integrate(|x| (62.0 * x).cos(), 0.0, 1.0, 0.0)));
    let wave = receiver
        .recv_timeout(std::time::Duration::from_secs(20))
        .expect("an end");
    assert!(
        (wave.integral - f64::sin(62.0) / 62.0).abs() < 1e-15,
        "{wave:?}"
    );
}
