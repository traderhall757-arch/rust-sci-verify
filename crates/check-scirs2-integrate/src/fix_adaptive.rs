//! `scirs2_integrate_fix`'s Gauss-Kronrod functions and sums where the datasets do not look: the rules
//! themselves, the numbers of evaluations, the options, and the limits that are errors.

use scirs2_core::ndarray::{Array1, arr1};
use scirs2_integrate_fix::cubature::{Bound, CubatureOptions, CubatureResult, cubature, nquad};
use scirs2_integrate_fix::quad::QuadOptions;
use scirs2_integrate_fix::quad_vec::{NormType, QuadRule, QuadVecOptions, QuadVecResult, quad_vec};
use scirs2_integrate_fix::{quad, simpson, trapezoid};

const INF: f64 = f64::INFINITY;

/// Whether a and b are the same but for `tolerance`, absolute.
#[track_caller]
fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance, "{a:e} is not {b:e}");
}

/// `quad_vec` with one application of a rule to every interval.
fn one_step(f: impl Fn(f64) -> f64, a: f64, b: f64, rule: QuadRule) -> QuadVecResult<f64> {
    let options = QuadVecOptions {
        epsabs: 0.0,
        epsrel: 0.0,
        limit: 1,
        rule,
        ..QuadVecOptions::default()
    };
    quad_vec(|x| arr1(&[f(x)]), a, b, Some(options)).unwrap()
}

/// The integral of x^n from a to b.
fn monomial(n: i32, a: f64, b: f64) -> f64 {
    (b.powi(n + 1) - a.powi(n + 1)) / f64::from(n + 1)
}

/// The degrees up to which a rule and the one that it is compared with are exact, by theory: 3n + 1 and
/// 2n - 1 for n Gauss nodes, and 1 for the trapezoidal rule. This holds only if all nodes and weights
/// are right, those for the samples next to the ends too.
#[test]
fn the_rules_are_exact_up_to_their_degrees() {
    for (rule, exact, compared, samples) in [
        (QuadRule::GK15, 22, 13, 17),
        (QuadRule::GK21, 31, 19, 23),
        (QuadRule::Trapezoid, 1, 1, 15),
    ] {
        for (a, b) in [(-1.0, 1.0), (0.25, 1.0), (1.0, -0.75)] {
            for n in 0..=exact + 2 {
                let result = one_step(|x| x.powi(n), a, b, rule);
                let right = (result.integral[0] - monomial(n, a, b)).abs() <= 1e-15;
                let error = result.error[0];
                assert!(right || n > exact, "{rule:?} x^{n} from {a} to {b}");
                assert!(error <= 1e-14 || n > compared, "{rule:?} x^{n}: {error:e}");
                assert_eq!((result.nfev, result.nintervals), (samples + 1, 1));
            }
        }
        let next = one_step(|x| x.powi(compared + 1), -1.0, 1.0, rule);
        assert!(next.error[0] > 1e-6, "{rule:?}: {next:?}");
    }
}

/// Options for `quad` with an absolute accuracy only.
fn within(abs_tol: f64, max_evals: usize) -> QuadOptions<f64> {
    QuadOptions {
        abs_tol,
        rel_tol: 0.0,
        max_evals,
        ..QuadOptions::default()
    }
}

/// An integrand with its range, the accuracy asked for and the integral.
type Case = (fn(f64) -> f64, f64, f64, f64, f64);

/// Each kind of integrand that decides where and how the range is split: the true value within the
/// error that is given, that error within the accuracy asked for, and the number of evaluations,
/// which a wrong step on the way would raise.
#[test]
fn quad_takes_few_evaluations() {
    let peak = 70.0_f64.atan() + 30.0_f64.atan();
    let wave = 100.0_f64.sin() / 100.0;
    let cases: [Case; 10] = [
        (f64::sqrt, 0.0, 1.0, 1e-10, 2.0 / 3.0),
        (f64::sqrt, 1.0, 0.0, 1e-10, -2.0 / 3.0),
        (|x| (1.0 - x).sqrt(), 0.0, 1.0, 1e-10, 2.0 / 3.0),
        (|x| x.powf(-0.9), 0.0, 1.0, 1e-10, 10.0),
        (|x| (1.0 - x).powf(-0.5), 0.0, 1.0, 1e-5, 2.0),
        (|x| (x - 0.3).abs(), 0.0, 1.0, 1e-10, 0.29),
        (|x| f64::from(x >= 0.3), 0.0, 1.0, 1e-10, 0.7),
        (|x| 0.01 / (1e-4 + (x - 0.3).powi(2)), 0.0, 1.0, 1e-10, peak),
        (|x| (100.0 * x).cos(), 0.0, 1.0, 1e-10, wave),
        (|x| x.powi(19), 0.0, 1.0, 1e-10, 0.05),
    ];
    let mut counts = Vec::new();
    for (i, (f, a, b, accuracy, exact)) in cases.into_iter().enumerate() {
        let result = quad(f, a, b, Some(within(accuracy, 50_000))).unwrap();
        let size = result.abs_error + 1e-14;
        close(result.value, exact, size);
        assert!(result.abs_error <= accuracy && result.converged, "{i}");
        counts.push(result.n_evals);
    }
    assert_eq!(counts, [345, 345, 345, 851, 391, 621, 1357, 483, 713, 23]);
}

/// `max_evals` is a limit, and enough when it is exactly what the accuracy takes.
#[test]
fn quad_keeps_to_max_evals() {
    let wave = |x: f64| (20.0 * x).cos();
    let needed = quad(wave, 0.0, 1.0, Some(within(1e-10, 50_000)))
        .unwrap()
        .n_evals;
    assert_eq!(needed, 69);
    assert_eq!(
        quad(wave, 0.0, 1.0, Some(within(1e-10, 69)))
            .unwrap()
            .n_evals,
        69
    );
    let message = quad(wave, 0.0, 1.0, Some(within(1e-10, 68)))
        .unwrap_err()
        .to_string();
    assert!(
        message.contains("after 23 function evaluations"),
        "{message}"
    );
}

/// The two tolerances add up, `use_abs_error` takes the absolute one alone, and the relative one is
/// for the size of the integral, whatever its sign.
#[test]
fn quad_uses_the_accuracy_that_is_asked_for() {
    let f = |x: f64| -1e6 * x.sqrt();
    let evaluations = |abs_tol: f64, rel_tol: f64, use_abs_error: bool| {
        let options = QuadOptions {
            rel_tol,
            use_abs_error,
            ..within(abs_tol, 5000)
        };
        let result = quad(f, 0.0, 1.0, Some(options)).unwrap();
        assert!(result.abs_error <= abs_tol + rel_tol * 2e6 / 3.0);
        close(result.value, -2e6 / 3.0, result.abs_error);
        result.n_evals
    };
    let coarse = evaluations(1.0, 0.0, false);
    let fine = evaluations(1e-4, 0.0, false);
    assert!(coarse < fine, "{coarse} {fine}");
    assert_eq!(evaluations(0.0, 1.5e-6, false), coarse);
    assert_eq!(evaluations(1e-4, 1.5e-6, true), fine);
    assert!(evaluations(1e-4, 1.5e-6, false) <= coarse);
}

/// Limits that are infinite or NaN are an error, an empty range gives 0, and a function that is
/// infinite or NaN inside is an error and no endless loop.
#[test]
fn quad_has_errors_where_it_cannot_integrate() {
    let run = |f: fn(f64) -> f64, a, b| quad(f, a, b, Some(within(1e-10, 5000)));
    for (a, b) in [(0.0, INF), (-INF, 0.0), (0.0, f64::NAN), (f64::NAN, 1.0)] {
        let message = run(|x| (-x * x).exp(), a, b).unwrap_err().to_string();
        assert!(message.contains("must be finite"), "{message}");
    }
    let empty = run(|_| 1.0, 2.0, 2.0).unwrap();
    assert_eq!((empty.value, empty.abs_error), (0.0, 0.0));
    for f in [
        (|x| 1.0 / (x - 0.5).abs()) as fn(f64) -> f64,
        |x| 1.0 / x,
        |x| if x > 0.7 { f64::NAN } else { x },
        |x| if x > 0.7 { INF } else { x },
    ] {
        assert!(run(f, 0.0, 1.0).is_err());
    }
}

/// Simpson's rule with 1,000 steps, on request.
#[test]
fn quad_with_use_simpson_is_simpson() {
    let options = QuadOptions {
        use_simpson: true,
        ..QuadOptions::default()
    };
    let result = quad(f64::exp, 0.0, 1.0, Some(options)).unwrap();
    assert_eq!(result.value, simpson(f64::exp, 0.0, 1.0, 1000).unwrap());
    assert_eq!((result.n_evals, result.converged), (1001, true));
}

/// Single precision ends too: the smallest parts depend on the type's precision.
#[test]
fn quad_in_single_precision() {
    for (f, exact) in [
        (f32::sqrt as fn(f32) -> f32, 2.0_f32 / 3.0),
        (|x| x.powf(-0.5), 2.0),
        (|x| (x - 0.3).abs(), 0.29),
    ] {
        let options = QuadOptions {
            abs_tol: 1e-5_f32,
            rel_tol: 0.0,
            max_evals: 5000,
            ..QuadOptions::default()
        };
        let result = quad(f, 0.0_f32, 1.0, Some(options)).unwrap();
        assert!((result.value - exact).abs() <= 1e-5, "{result:?}");
    }
}

/// The rules on equal steps: no steps, an odd number, single steps, large numbers, infinite ones, and
/// a sum that needs the digits that plain addition loses.
#[test]
fn trapezoid_and_simpson_at_their_limits() {
    assert_eq!(trapezoid(|_| 1.0, 0.0, 1.0, 0), 0.0);
    assert_eq!(simpson(|_| 1.0, 0.0, 1.0, 0).unwrap(), 0.0);
    assert!(simpson(|_| 1.0, 0.0, 1.0, 3).is_err());
    assert_eq!(trapezoid(|x| x, 1.0, 3.0, 1), 4.0);
    assert_eq!(trapezoid(|x| x * x, 0.0, 3.0, 3), 9.5);
    assert_eq!(simpson(|x| x * x, 0.0, 3.0, 2).unwrap(), 9.0);
    close(
        simpson(|x: f64| x.powi(4), 0.0, 1.0, 4).unwrap(),
        0.200_520_833_333_333_33,
        1e-16,
    );

    // Terms of up to 4 times the largest number, whose integral is a tenth of it.
    let huge = f64::MAX;
    for sign in [1.0, -1.0] {
        for f in [
            (|_| f64::MAX) as fn(f64) -> f64,
            // Large only at the start, or only in the middle.
            |x| if x < 0.05 { f64::MAX } else { f64::MAX / 32.0 },
        ] {
            let g = |x| sign * f(x);
            let (rule, small) = (
                trapezoid(g, 0.0, 0.1, 10),
                trapezoid(|x| g(x) / 1024.0, 0.0, 0.1, 10),
            );
            close(rule / huge, small / huge * 1024.0, 1e-16);
            let (rule, small) = (
                simpson(g, 0.0, 0.1, 10),
                simpson(|x| g(x) / 1024.0, 0.0, 0.1, 10),
            );
            close(rule.unwrap() / huge, small.unwrap() / huge * 1024.0, 1e-16);
        }
    }
    // Many terms, each small enough by itself.
    let many = trapezoid(|_| huge / 100.0, 0.0, 1.0, 1000);
    close(many / huge, 0.01, 1e-17);
    // The correction of the sum so far is scaled with it.
    let late = |x: f64| if x > 0.95 { 1e307 } else { 0.1e290 + x };
    close(trapezoid(late, 0.0, 1.0, 100) / 1e307, 0.055, 1e-15);

    assert_eq!(trapezoid(|_| INF, 0.0, 1.0, 10), INF);
    assert_eq!(
        trapezoid(|x| if x == 0.5 { -INF } else { 1.0 }, 0.0, 1.0, 10),
        -INF
    );
    assert!(trapezoid(|x| if x == 0.5 { f64::NAN } else { 1.0 }, 0.0, 1.0, 10).is_nan());

    // 1 + 1e-17 (n - 1) and the like: a term too small to change the sum counts all the same.
    let lost = |x: f64| if x == 0.0 { 1.0 } else { 1e-17 };
    let exact = (1.0 + 1e-17 * 199_999.0) / 200_000.0;
    close(
        trapezoid(lost, 0.0, 1.0, 100_000) * 2e5 - 1.0,
        exact * 2e5 - 1.0,
        3e-16,
    );
    let single = trapezoid(|_| 0.1_f32, 0.0_f32, 1.0, 10_000);
    assert!((single - 0.1).abs() < 1e-8, "{single}");
}

/// `quad_vec` for f with two components, sqrt(x) and 1000 sqrt(1 - x), and an absolute accuracy.
fn two_components(options: QuadVecOptions) -> QuadVecResult<f64> {
    let f = |x: f64| arr1(&[x.sqrt(), 1000.0 * (1.0 - x).sqrt()]);
    let result = quad_vec(f, 0.0, 1.0, Some(options)).unwrap();
    for (i, exact) in [(0, 2.0 / 3.0), (1, 2000.0 / 3.0)] {
        close(result.integral[i], exact, result.error[i] + 1e-12);
    }
    result
}

/// The norm of the errors is compared with both tolerances, and `limit` with the subintervals.
#[test]
fn quad_vec_uses_its_options() {
    let options = |epsabs, epsrel, norm, limit| QuadVecOptions {
        epsabs,
        epsrel,
        norm,
        limit,
        ..QuadVecOptions::default()
    };
    let max = two_components(options(1e-6, 0.0, NormType::Max, 200));
    assert!(max.success && max.error[0].max(max.error[1]) <= 1e-6);
    // Two equal errors are sqrt(2) times as large in the norm L2, so that some accuracies take more.
    let mut intervals = [0, 0];
    for tenths in 40..80 {
        let accuracy = 10.0_f64.powf(-f64::from(tenths) / 10.0);
        for (sum, norm) in intervals.iter_mut().zip([NormType::Max, NormType::L2]) {
            let f = |x: f64| arr1(&[x.sqrt(), -x.sqrt()]);
            let options = options(accuracy, 0.0, norm, 200);
            let result = quad_vec(f, 0.0, 1.0, Some(options)).unwrap();
            let factor = if norm == NormType::L2 {
                2.0_f64.sqrt()
            } else {
                1.0
            };
            assert!(result.success && factor * result.error[0] <= accuracy * (1.0 + 1e-12));
            *sum += result.nintervals;
        }
    }
    assert!(intervals[0] < intervals[1], "{intervals:?}");
    // The relative accuracy is that of the norm of the integrals.
    let relative = two_components(options(0.0, 1.5e-9, NormType::Max, 200));
    assert_eq!(relative.nintervals, max.nintervals);
    let either = two_components(options(1e-6, 1e-14, NormType::Max, 200));
    assert_eq!(either.nintervals, max.nintervals);
    // One interval less than it takes is not enough.
    let enough = two_components(options(1e-6, 0.0, NormType::Max, max.nintervals));
    assert_eq!((enough.success, enough.nintervals), (true, max.nintervals));
    let less = two_components(options(1e-6, 0.0, NormType::Max, max.nintervals - 1));
    assert_eq!((less.success, less.nintervals), (false, max.nintervals - 1));
    assert_eq!(less.nfev, 1 + 23 * (2 * less.nintervals - 1));
}

/// Breakpoints: those outside and those given twice are left out, and the order is that of the range.
#[test]
fn quad_vec_starts_at_the_breakpoints() {
    let f = |x: f64| arr1(&[(x - 0.3).abs() + f64::from(x > 0.6)]);
    let points = vec![0.6, 7.0, 0.3, 0.3, -2.0, 1.0, 0.0];
    for (a, b, sign) in [(0.0, 1.0, 1.0), (1.0, 0.0, -1.0)] {
        let options = QuadVecOptions {
            points: Some(points.clone()),
            ..QuadVecOptions::default()
        };
        let result = quad_vec(f, a, b, Some(options)).unwrap();
        close(result.integral[0], sign * 0.69, 1e-15);
        assert_eq!((result.nintervals, result.success), (3, true));
        assert_eq!(result.nfev, 1 + 3 * 23);
    }
}

/// Limits that `quad_vec` does not take, and ranges without a length.
#[test]
fn quad_vec_at_the_limits_of_its_range() {
    let f = |x: f64| arr1(&[x, 1.0]);
    for (a, b) in [(0.0, INF), (-INF, 0.0), (f64::NAN, 1.0)] {
        assert!(quad_vec(f, a, b, None).is_err());
    }
    for (a, b) in [
        (2.0, 2.0),
        (1e16, 1e16 + 2.0),
        (-1e16, -1e16 + 2.0),
        (0.0, 0.0),
    ] {
        let empty = quad_vec(f, a, b, None).unwrap();
        assert_eq!((empty.nfev, empty.nintervals, empty.success), (1, 0, true));
        assert_eq!(empty.integral, arr1(&[0.0, 0.0]));
        assert_eq!(empty.error, arr1(&[0.0, 0.0]));
    }
    for (a, b) in [(1.0, 1.0 + 1e-12), (-1.0, -1.0 + 1e-12), (0.0, 1e-300)] {
        let short = quad_vec(f, a, b, None).unwrap();
        close(short.integral[1] / (b - a), 1.0, 1e-15);
    }
}

/// The trapezoidal rule reports the difference between 14 steps and every other point.
#[test]
fn quad_vec_with_the_trapezoidal_rule() {
    let result = one_step(|x| x * x, 0.0, 1.0, QuadRule::Trapezoid);
    // The rule with n steps is off by 1 / (6 n^2).
    close(result.integral[0], 1.0 / 3.0 + 1.0 / 1176.0, 1e-15);
    close(result.error[0], 1.0 / 294.0 - 1.0 / 1176.0, 1e-15);
    let options = QuadVecOptions {
        epsabs: 1e-6,
        epsrel: 0.0,
        limit: 1000,
        rule: QuadRule::Trapezoid,
        ..QuadVecOptions::default()
    };
    let result = quad_vec(|x| arr1(&[x.exp()]), 0.0, 1.0, Some(options)).unwrap();
    assert!(result.success);
    close(result.integral[0], 1.0_f64.exp_m1(), 1e-6);
}

/// Options for `cubature` with an absolute accuracy only.
fn cubed(abs_tol: f64, max_evals: usize) -> CubatureOptions<f64> {
    CubatureOptions {
        abs_tol,
        rel_tol: 0.0,
        max_evals,
        ..CubatureOptions::default()
    }
}

/// A function of one variable, its range and its integral.
type Factor = (fn(f64) -> f64, Bound<f64>, Bound<f64>, f64);

/// `cubature` of a function that is a product, with the integrals of its factors.
fn product(factors: &[Factor], options: CubatureOptions<f64>) -> CubatureResult<f64> {
    let bounds: Vec<_> = factors.iter().map(|&(_, a, b, _)| (a, b)).collect();
    let f = |x: &Array1<f64>| {
        x.iter()
            .zip(factors)
            .map(|(&x, factor)| factor.0(x))
            .product()
    };
    let result = cubature(f, &bounds, Some(options)).unwrap();
    let exact: f64 = factors.iter().map(|factor| factor.3).product();
    close(result.value, exact, result.abs_error + 1e-14);
    result
}

/// Every kind of range, and in two dimensions with each other. The ranges have their middle where the
/// function is not, so that a range taken for another shows.
#[test]
fn cubature_over_infinite_ranges() {
    use Bound::{Finite, NegInf, PosInf};
    let bell = std::f64::consts::PI.sqrt();
    let ranges: [Factor; 4] = [
        (|x| x * x, Finite(1.0), Finite(2.0), 7.0 / 3.0),
        (|x| (3.0 - x).exp(), Finite(3.0), PosInf, 1.0),
        (|x| (x + 2.0).exp(), NegInf, Finite(-2.0), 1.0),
        (|x| (-(x - 1.0).powi(2)).exp(), NegInf, PosInf, bell),
    ];
    for &first in &ranges {
        let one = product(&[first], cubed(1e-10, 50_000));
        for &second in &ranges {
            let two = product(&[first, second], cubed(1e-8, 1_000_000));
            assert!(one.converged && two.converged);
        }
    }
}

/// Limits in the wrong order or infinite on the wrong side, and no dimension at all.
#[test]
fn cubature_has_errors_for_impossible_ranges() {
    use Bound::{Finite, NegInf, PosInf};
    let run = |bounds: &[(Bound<f64>, Bound<f64>)]| cubature(|_: &Array1<f64>| 1.0, bounds, None);
    for (bounds, words) in [
        ((PosInf, PosInf), "Lower bound"),
        ((PosInf, Finite(1.0)), "Lower bound"),
        ((NegInf, NegInf), "Upper bound cannot"),
        ((Finite(0.0), NegInf), "Upper bound cannot"),
        ((Finite(1.0), Finite(1.0)), "must be greater"),
        ((Finite(2.0), Finite(1.0)), "must be greater"),
    ] {
        let message = run(&[(Finite(0.0), Finite(1.0)), bounds])
            .unwrap_err()
            .to_string();
        assert!(message.contains(words), "{message}");
    }
    assert!(run(&[]).is_err());
}

/// The rule goes by `max_evals`: 21 nodes if a quarter of it is enough for them in every
/// dimension, 15 if all of it is, and else 7. Its application in every dimension is always made.
#[test]
fn cubature_picks_the_rule_by_max_evals() {
    let smooth = |x: &[f64]| (x[0] * x[1] * x[2]).cos();
    for (max_evals, evaluations) in [
        (4 * 12_167, 12_167),
        (4 * 12_167 - 1, 4_913),
        (4_913, 4_913),
        (4_912, 2_415),
        (1, 343),
    ] {
        let result = nquad(smooth, &[(0.0, 1.0); 3], Some(cubed(1e-8, max_evals))).unwrap();
        close(result.value, 0.981_810_799_391_358, 1e-15);
        assert_eq!(result.n_evals, evaluations, "{max_evals}");
        assert_eq!(result.converged, max_evals != 1);
        assert_eq!(result.converged, result.abs_error <= 1e-8);
    }
    // The 7 nodes are exact up to degree 13, and the other rule through six of them up to 5.
    let run = |n: i32| {
        let f = move |x: &[f64]| x.iter().map(|x| x.powi(n)).sum::<f64>();
        let result = nquad(f, &[(-1.0, 1.0); 4], Some(cubed(0.0, 1))).unwrap();
        close(result.value, 4.0 * 8.0 * monomial(n, -1.0, 1.0), 1e-13);
        result.abs_error
    };
    for n in 0..=13 {
        let error = run(n);
        assert_eq!(error > 1e-12, n > 5 && n % 2 == 0, "x^{n}: {error:e}");
    }
}

/// Functions that need splits: the error covers the inner integrals too, and the evaluations stay
/// within `max_evals`.
#[test]
fn nquad_takes_few_evaluations() {
    // The function, the ranges, the accuracy asked for and the integral.
    type Case = (fn(&[f64]) -> f64, &'static [(f64, f64)], f64, f64);
    let square: &'static [(f64, f64)] = &[(0.0, 1.0), (0.0, 1.0)];
    let oblong: &'static [(f64, f64)] = &[(0.0, 1.0), (0.0, 2.0)];
    let cases: [Case; 4] = [
        (|x| (x[0] * x[1]).sqrt(), square, 1e-8, 4.0 / 9.0),
        (|x| (x[0] - x[1]).abs(), square, 1e-6, 1.0 / 3.0),
        (|x| (x[0] - 0.3).abs(), square, 1e-6, 0.29),
        (|x| (x[1] - 0.3).abs(), oblong, 1e-6, 1.49),
    ];
    let mut counts = Vec::new();
    for (i, (f, ranges, accuracy, exact)) in cases.into_iter().enumerate() {
        let result = nquad(f, ranges, Some(cubed(accuracy, 1_000_000))).unwrap();
        close(result.value, exact, result.abs_error);
        assert!(result.converged && result.abs_error <= accuracy, "{i}");
        counts.push(result.n_evals);
        let short = nquad(f, ranges, Some(cubed(accuracy, 3000))).unwrap();
        close(short.value, exact, short.abs_error);
        assert!(short.n_evals <= 3000, "{i}");
    }
    assert_eq!(counts, [86_779, 6_647, 6_877, 8_993]);
    let coarse = CubatureOptions {
        rel_tol: 1e-3,
        ..cubed(0.0, 1_000_000)
    };
    let result = nquad(|x| -1e6 * (x[0] - x[1]).abs(), square, Some(coarse)).unwrap();
    assert!(result.converged && result.abs_error <= 334.0);
}

/// `max_recursion_depth` limits the splits of each part.
#[test]
fn cubature_keeps_to_the_depth() {
    for depth in 0..5 {
        let options = CubatureOptions {
            max_recursion_depth: depth,
            ..cubed(0.0, 1_000_000)
        };
        let result = nquad(|x| x[0].powf(-0.5), &[(0.0, 1.0)], Some(options)).unwrap();
        // Every part but the one next to 0 is good enough after a split or two.
        assert_eq!(
            (result.n_evals, result.converged),
            (23 * (2 * depth + 1), false)
        );
    }
}

/// With `log` the integrand is given by its logarithm, and the result is the integral itself.
#[test]
fn cubature_of_a_logarithm() {
    let options = CubatureOptions {
        log: true,
        ..cubed(1e-10, 100_000)
    };
    let result = nquad(|x| -x[0] - 2.0 * x[1], &[(0.0, 1.0); 2], Some(options)).unwrap();
    let exact = (-1.0_f64).exp_m1() * (-2.0_f64).exp_m1() / 2.0;
    close(result.value, exact, 1e-15);
}

/// Only numbers inside the range are sampled, for the number of components too.
#[test]
fn quad_vec_stays_inside_the_range() {
    use std::cell::RefCell;
    for (a, b, points) in [
        (3.0, 3.0, None),
        (3.0, 5.0, None),
        (3.0, 5.0, Some(vec![4.5])),
        (-0.25, -0.5, None),
    ] {
        let seen = RefCell::new(Vec::new());
        let options = QuadVecOptions {
            points,
            ..QuadVecOptions::default()
        };
        let f = |x: f64| {
            seen.borrow_mut().push(x);
            arr1(&[x])
        };
        quad_vec(f, a, b, Some(options)).unwrap();
        let (least, most) = (a.min(b), a.max(b));
        for x in seen.into_inner() {
            assert!((least..=most).contains(&x), "{x} from {a} to {b}");
        }
    }
}

/// The sums are formed anew where a large part has gone: what the first panel takes for the integral of a
/// function with one large value leaves a rounding error of 16.
#[test]
fn quad_vec_forgets_the_first_estimates() {
    let f = |x: f64| arr1(&[if x == 0.5 { 1e18 } else { x }]);
    let options = QuadVecOptions {
        epsabs: 1e-10,
        epsrel: 0.0,
        ..QuadVecOptions::default()
    };
    let result = quad_vec(f, 0.0, 1.0, Some(options)).unwrap();
    assert_eq!((result.success, result.nintervals), (true, 4));
    close(result.integral[0], 0.5, 1e-15);
    // Here some of the error is left when the large value has gone.
    let f = |x: f64| arr1(&[if x == 0.5 { 1e18 } else { 1e5 * x.sqrt() }]);
    let options = QuadVecOptions {
        epsabs: 1e-5,
        epsrel: 0.0,
        ..QuadVecOptions::default()
    };
    let result = quad_vec(f, 0.0, 1.0, Some(options)).unwrap();
    assert!(result.success, "{result:?}");
    close(result.integral[0], 2e5 / 3.0, 1e-5);
    // Two halves without any error.
    let f = |x: f64| arr1(&[f64::from(x == 0.5)]);
    let result = quad_vec(f, 0.0, 1.0, None).unwrap();
    assert_eq!((result.success, result.nintervals), (true, 2));
    assert_eq!((result.integral[0], result.error[0]), (0.0, 0.0));
    // An infinite value goes the same way.
    let pole = |x: f64| arr1(&[(x - 0.5).abs().powf(-0.25)]);
    let options = QuadVecOptions {
        epsabs: 1e-8,
        epsrel: 0.0,
        ..QuadVecOptions::default()
    };
    let result = quad_vec(pole, 0.0, 1.0, Some(options)).unwrap();
    assert!(result.success);
    close(result.integral[0], 2.0 * 0.5_f64.powf(0.75) / 0.75, 1e-8);
}

/// Large errors take as many evaluations as small ones, relative to the accuracy.
#[test]
fn quad_does_not_depend_on_the_unit() {
    let unit = 2.0_f64.powi(60);
    let evaluations = |unit: f64| {
        let options = within(1e-9 * unit, 50_000);
        let f = |x: f64| unit * ((x - 0.3).abs() + x.sqrt() + (1.0 - x).sqrt());
        let result = quad(f, 0.0, 1.0, Some(options)).unwrap();
        close(result.value / unit, 0.29 + 4.0 / 3.0, 1e-9);
        result.n_evals
    };
    assert_eq!(evaluations(unit), evaluations(1.0));
    assert_eq!(evaluations(1.0 / unit), evaluations(1.0));
}

/// Where no accuracy is enough, the splits end when nothing but rounding is left, or when the
/// panels have too few numbers.
#[test]
fn quad_vec_splits_no_further_than_it_helps() {
    let intervals = |f: fn(f64) -> f64, a: f64, b: f64| {
        let options = QuadVecOptions {
            epsabs: 0.0,
            epsrel: 0.0,
            limit: 1000,
            ..QuadVecOptions::default()
        };
        let result = quad_vec(|x| arr1(&[f(x)]), a, b, Some(options)).unwrap();
        (result.nintervals, result.success)
    };
    assert_eq!(intervals(|x| x.sqrt() + 0.1, 0.0, 1.0), (21, false));
    let step = |x| f64::from(x > 1.0 + 0.7e-13);
    assert_eq!(intervals(step, 1.0, 1.0 + 1e-13), (1, false));
    assert_eq!(intervals(step, 1.0, 1.0 + 1e-12), (3, false));
}

/// The error covers those of the inner integrals, times dx/dt where the outer range is infinite.
#[test]
fn cubature_adds_up_the_inner_errors() {
    use Bound::{Finite, PosInf};
    let kink = |x: f64| (x - 0.3).abs();
    let (range, decay) = ((Finite(0.0), Finite(1.0)), (Finite(0.0), PosInf));
    let inner = cubature(|x: &Array1<f64>| kink(x[0]), &[range], Some(cubed(0.0, 1))).unwrap();
    let f = |x: &Array1<f64>| (-x[0]).exp() * kink(x[1]);
    let outer = cubature(f, &[decay, range], Some(cubed(0.0, 1))).unwrap();
    close(outer.value, 0.29, outer.abs_error);
    assert!(outer.abs_error >= 0.99 * inner.abs_error);
    // A relative accuracy costs what the absolute one of the same size does.
    let f = |x: &[f64]| 1e6 * (x[0] - x[1]).abs();
    let square = [(0.0, 1.0); 2];
    let options = CubatureOptions {
        rel_tol: 1e-6,
        ..cubed(0.0, 1_000_000)
    };
    let relative = nquad(f, &square, Some(options)).unwrap();
    let absolute = nquad(f, &square, Some(cubed(0.25, 1_000_000))).unwrap();
    assert!(relative.converged && relative.n_evals < 2 * absolute.n_evals);
}

/// An outer range is not split for what the inner integrals leave: the evaluations are those of
/// one inner integral at each of the 23 places.
#[test]
fn cubature_splits_only_where_it_helps() {
    let options = || CubatureOptions {
        max_recursion_depth: 2,
        ..cubed(0.0, 1_000_000)
    };
    let inner = nquad(|x| (x[0] - 0.3).abs(), &[(0.0, 1.0)], Some(options())).unwrap();
    let outer = nquad(|x| (x[1] - 0.3).abs(), &[(0.0, 1.0); 2], Some(options())).unwrap();
    assert!(!inner.converged && !outer.converged);
    assert_eq!(outer.n_evals, 23 * inner.n_evals);
    close(outer.abs_error, inner.abs_error, 1e-15);
}
