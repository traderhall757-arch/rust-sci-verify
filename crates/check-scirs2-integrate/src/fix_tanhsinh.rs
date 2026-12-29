//! `scirs2_integrate_fix::tanhsinh` where the datasets do not look: its levels and splits, the
//! numbers of evaluations, logarithms, and limits that are errors.

use std::f64::consts::PI;

use scirs2_integrate_fix::tanhsinh::{TanhSinhOptions, TanhSinhResult, tanhsinh};

const INF: f64 = f64::INFINITY;

/// Options with an absolute accuracy only.
fn within(atol: f64) -> TanhSinhOptions {
    TanhSinhOptions {
        atol,
        rtol: 0.0,
        ..TanhSinhOptions::default()
    }
}

/// Runs `tanhsinh` and compares with the integral: off by the error given at most, or rounding.
#[track_caller]
fn run(
    f: impl Fn(f64) -> f64,
    (a, b): (f64, f64),
    options: TanhSinhOptions,
    exact: f64,
) -> TanhSinhResult<f64> {
    let result = tanhsinh(f, a, b, Some(options)).unwrap();
    let off = (result.integral - exact).abs();
    assert!(
        off <= result.error + 4e-15 * exact.abs().max(1.0),
        "{exact:e}, off by {off:e}: {result:?}"
    );
    result
}

/// An integrand, the limits, the accuracy asked for and the integral.
type Case = (fn(f64) -> f64, (f64, f64), f64, f64);

/// Smooth integrands and those with poles at the ends take no split, others take a few: the numbers
/// of evaluations, which a wrong step on the way would raise.
#[test]
fn tanhsinh_takes_few_evaluations() {
    let peak = 70.0_f64.atan() + 30.0_f64.atan();
    let cases: [Case; 14] = [
        (f64::sqrt, (0.0, 1.0), 1e-10, 2.0 / 3.0),
        (|x| x.powf(-0.9), (0.0, 1.0), 1e-10, 10.0),
        (|x| x.powf(-0.95), (0.0, 1.0), 1e-10, 20.0),
        (
            |x| (x - 2.0).powf(-0.25),
            (2.0, 5.0),
            1e-10,
            3.0_f64.powf(0.75) / 0.75,
        ),
        (|x| (-x).powf(-0.75), (-1.0, 0.0), 1e-10, 4.0),
        (|x| (x - 0.3).abs(), (0.0, 1.0), 1e-10, 0.29),
        (|x| f64::from(x >= 0.3), (0.0, 1.0), 1e-8, 0.7),
        (
            |x| 0.01 / (1e-4 + (x - 0.3).powi(2)),
            (0.0, 1.0),
            1e-10,
            peak,
        ),
        (
            |x| (100.0 * x).cos(),
            (0.0, 1.0),
            1e-10,
            0.01 * 100.0_f64.sin(),
        ),
        (|x| (-x).exp(), (0.0, INF), 1e-10, 1.0),
        (|x| (3.0 - x).exp(), (3.0, INF), 1e-10, 1.0),
        (|x| (x + 2.0).exp(), (-INF, -2.0), 1e-10, 1.0),
        (|x| (1.0 + x * x).recip(), (-INF, INF), 1e-10, PI),
        (
            |x| 100.0 / (1.0 + (100.0 * (x - 7.0)).powi(2)),
            (-INF, INF),
            1e-10,
            PI,
        ),
    ];
    let mut counts = Vec::new();
    for (f, range, accuracy, exact) in cases {
        let result = run(f, range, within(accuracy), exact);
        assert!(result.success && result.error <= accuracy, "{result:?}");
        counts.push((result.nfev, result.max_level));
        // The other way round, the same with the other sign.
        let back = run(f, (range.1, range.0), within(accuracy), -exact);
        assert_eq!((back.nfev, back.error), (result.nfev, result.error));
    }
    let first = [
        (148, 4),
        (148, 4),
        (74, 3),
        (101, 4),
        (148, 4),
        (2158, 4),
        (3504, 4),
    ];
    assert_eq!(counts[..7], first);
    let second = [
        (1550, 7),
        (1187, 7),
        (391, 5),
        (296, 5),
        (296, 5),
        (391, 5),
        (2204, 6),
    ];
    assert_eq!(counts[7..], second);
}

/// The accuracy that is asked for: either tolerance is enough, the relative one is for the size of the
/// integral, and for a logarithm of a size below 1 it is absolute.
#[test]
fn tanhsinh_uses_both_tolerances() {
    let run = |atol, rtol| {
        let options = TanhSinhOptions {
            rtol,
            ..within(atol)
        };
        run(|x| -1e6 * (x - 0.3).abs(), (0.0, 1.0), options, -0.29e6)
    };
    let fine = run(1e-2, 0.0);
    let coarse = run(1e2, 0.0);
    assert!(coarse.nfev < fine.nfev);
    assert_eq!(run(1e-2, 1e2 / 0.29e6).nfev, coarse.nfev);
    assert_eq!(run(1e2, 1e-2 / 0.29e6).nfev, coarse.nfev);
    assert_eq!(run(0.0, 1e-2 / 0.29e6).nfev, fine.nfev);
    assert!(coarse.success && fine.success);
}

/// Without a level or an accuracy that is enough, `success` is false, after no more evaluations than
/// all levels take and one more step.
#[test]
fn tanhsinh_keeps_to_its_levels() {
    let step = |x: f64| f64::from(x >= 0.3);
    let mut counts = Vec::new();
    for max_level in 0..7 {
        let options = TanhSinhOptions {
            max_level,
            ..within(1e-300)
        };
        let result = run(step, (0.0, 1.0), options, 0.7);
        assert!(
            !result.success && result.max_level <= max_level,
            "{result:?}"
        );
        counts.push((result.nfev, result.max_level));
    }
    assert_eq!(
        counts,
        [
            (27, 0),
            (51, 1),
            (99, 2),
            (199, 3),
            (472, 3),
            (822, 4),
            (1650, 3)
        ]
    );
    // From the third level on, or from `min_level` if that is higher.
    let mut counts = Vec::new();
    for min_level in [0, 3, 4, 6, 20] {
        let options = TanhSinhOptions {
            min_level,
            ..within(1.0)
        };
        let result = run(|x| x, (0.0, 1.0), options, 0.5);
        assert!(result.success);
        counts.push((result.nfev, result.max_level));
    }
    assert_eq!(counts, [(74, 3), (74, 3), (148, 4), (594, 6), (9495, 10)]);
}

/// Infinite or NaN values, jumps, and ranges that cannot be split any more end without success.
#[test]
fn tanhsinh_ends_where_it_cannot_integrate() {
    let options = || Some(within(1e-10));
    for f in [
        (|x| 1.0 / x) as fn(f64) -> f64,
        |x| (x - 0.4).abs().recip(),
        |x| if x > 0.7 { f64::NAN } else { x },
        |x| if x > 0.7 { INF } else { x },
    ] {
        assert!(!tanhsinh(f, 0.0, 1.0, options()).unwrap().success);
    }
    // Ranges of a few numbers, near 1 and near 1e300.
    for (a, b) in [
        (1.0, 1.0 + 1e-14),
        (1e300, 1e300 * (1.0 + 1e-14)),
        (-1.0 - 1e-14, -1.0),
    ] {
        let result = tanhsinh(|_| 1.0, a, b, Some(within(0.0))).unwrap();
        assert!((result.integral / (b - a) - 1.0).abs() < 0.2, "{result:?}");
    }
    for (a, b) in [(1e300, INF), (-INF, -1e300), (f64::MAX, INF)] {
        let result = tanhsinh(|x| (1e200 / x).powi(2), a, b, options()).unwrap();
        assert!(!result.success, "{result:?}");
    }
    // No number lies between these two.
    let result = tanhsinh(|_| 1.0, 1.0, 1.0 + f64::EPSILON, options()).unwrap();
    assert!(!result.success && result.nfev == 0, "{result:?}");
}

/// NaN limits and twice the same infinity are errors, an empty range gives 0, or -inf for a logarithm.
#[test]
fn tanhsinh_has_errors_for_impossible_ranges() {
    let log = |log| {
        Some(TanhSinhOptions {
            log,
            ..TanhSinhOptions::default()
        })
    };
    for (a, b) in [(0.0, f64::NAN), (f64::NAN, 0.0), (INF, INF), (-INF, -INF)] {
        assert!(tanhsinh(|x| x, a, b, log(false)).is_err(), "{a} {b}");
    }
    let empty = tanhsinh(|x| x, 3.0, 3.0, log(false)).unwrap();
    assert_eq!((empty.integral, empty.error, empty.nfev), (0.0, 0.0, 0));
    assert!(empty.success);
    assert_eq!(tanhsinh(|x| x, 3.0, 3.0, log(true)).unwrap().integral, -INF);
    assert!(tanhsinh(|x| x, 1.0, 0.0, log(true)).is_err());
}

/// Logarithms of integrals of every size, with the evaluations that the integral itself takes.
#[test]
fn tanhsinh_of_logarithms() {
    // The logarithm of the integrand, the limits and the logarithm of the integral.
    type Case = (fn(f64) -> f64, (f64, f64), f64);
    let cases: [Case; 7] = [
        (|x| 1e5 - x, (0.0, INF), 1e5),
        (|x| -1e5 - x, (0.0, INF), -1e5),
        (|x| x, (-INF, 700.0), 700.0),
        (|x| -x * x, (-INF, INF), PI.ln() / 2.0),
        (|x| -0.5 * x.ln(), (0.0, 1.0), 2.0_f64.ln()),
        (
            |x| (x - 0.3).abs().ln() - 1e3,
            (0.0, 1.0),
            0.29_f64.ln() - 1e3,
        ),
        // The integral is 1, and its logarithm 0.
        (|x| 2.0_f64.ln() + x.ln(), (0.0, 1.0), 0.0),
    ];
    let mut counts = Vec::new();
    for (f, range, exact) in cases {
        let options = TanhSinhOptions {
            log: true,
            ..within(1e-10)
        };
        let result = run(f, range, options, exact);
        assert!(result.success, "{result:?}");
        counts.push(result.nfev);
    }
    assert_eq!(counts, [391, 391, 290, 781, 148, 2490, 148]);
    // A relative accuracy counts from 1 on: here 1e-6, not 1e-6 times nearly 0.
    let relative = |size: f64| {
        let options = TanhSinhOptions {
            log: true,
            rtol: 1e-6,
            ..within(0.0)
        };
        let f = |x: f64| (x - 0.3).abs().ln() + size;
        run(f, (0.0, 1.0), options, 0.29_f64.ln() + size)
    };
    let (small, large) = (relative(-(0.29_f64.ln())), relative(1e4));
    assert!(small.success && small.error <= 1e-6 && small.error > 1e-9);
    assert!(large.success && large.error <= 1e-2 && large.nfev < small.nfev);
    // The integral of 0 is 0.
    let options = TanhSinhOptions {
        log: true,
        ..TanhSinhOptions::default()
    };
    let nothing = tanhsinh(|_| -INF, 0.0, 1.0, Some(options)).unwrap();
    assert_eq!((nothing.integral, nothing.success), (-INF, true));
    let nothing = tanhsinh(|_| 0.0, 0.0, 1.0, None).unwrap();
    assert_eq!(
        (nothing.integral, nothing.error, nothing.success),
        (0.0, 0.0, true)
    );
}

/// A range is not split unless it holds more than about 1,000 numbers.
#[test]
fn tanhsinh_splits_no_range_of_a_few_numbers() {
    let evaluations = |a: f64, b: f64| {
        let step = |x: f64| f64::from(x > a + 0.7 * (b - a));
        let result = tanhsinh(step, a, b, Some(within(0.0))).unwrap();
        assert!(!result.success);
        result.nfev
    };
    let unit = f64::EPSILON;
    let [few, more] = [1000.0, 1001.0].map(|n| evaluations(1.0 - n * unit, 1.0));
    assert!(2 * few < more, "{few} {more}");
    // 1e300 + 1 is the same number as 1e300.
    let far = tanhsinh(|x| (1e200 / x).powi(2), 1e300, INF, Some(within(1e-10))).unwrap();
    assert_eq!(far.nfev, 3);
}

/// The error of an integrand with a kink comes from the changes before, relative to the integral of
/// the absolute value.
#[test]
fn tanhsinh_guesses_the_error_from_the_changes() {
    let error = |f: fn(f64) -> f64, exact| {
        let options = TanhSinhOptions {
            max_level: 3,
            ..within(1e-300)
        };
        run(f, (0.0, 1.0), options, exact).error
    };
    let guessed = error(|x| (x - 0.3).abs(), 0.29);
    assert!((guessed - 0.001_192_323_528_706).abs() < 1e-12, "{guessed}");
}
