//! `anofox_statistics_fix` where the datasets do not look: the means and intervals, one-sided and shifted tests,
//! several ranges, the ends of the parameters, and the errors. The values are mpmath's, at 50 digits, by the
//! routes of the datasets.

use std::f64::consts::{FRAC_1_PI, SQRT_2};

use anofox_statistics::correlation::KendallVariant;
use anofox_statistics::{Alternative, TTestKind, TTestResult};

use crate::calls::{Calls, FIX, RELEASE};

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;
const ALTERNATIVES: [Alternative; 3] = [
    Alternative::Less,
    Alternative::TwoSided,
    Alternative::Greater,
];

/// Whether `value` is `expected`, but for `tolerance` relative to it; infinite and NaN alike.
#[track_caller]
fn close(value: f64, expected: f64, tolerance: f64) {
    let same = value == expected || (value.is_nan() && expected.is_nan());
    assert!(
        same || (value - expected).abs() <= tolerance * expected.abs(),
        "{value:e}, not {expected:e}"
    );
}

const X: [f64; 4] = [1.0, 2.0, 4.0, 3.0];
const Y: [f64; 5] = [3.0, 5.0, 4.0, 7.0, 6.0];

/// A t-test by its alternative and level.
type Test<'a> = &'a dyn Fn(Alternative, Option<f64>) -> TTestResult;

/// The statistic and the degrees of freedom, the p-values of the three alternatives, and the limits at 90%, two-sided and
/// one-sided, of a test whose lengths are `scale` times those of the values given.
#[track_caller]
fn check_t_test(test: Test, [t, df]: [f64; 2], p: [f64; 3], limits: [f64; 4], scale: f64) {
    for (alternative, p) in ALTERNATIVES.into_iter().zip(p) {
        let r = test(alternative, Some(0.9));
        close(r.statistic, t, 3e-15);
        close(r.df, df, 3e-15);
        close(r.p_value, p, 1e-14);
        let (low, high) = match alternative {
            Alternative::TwoSided => (limits[0], limits[1]),
            Alternative::Less => (-INF, limits[3]),
            Alternative::Greater => (limits[2], INF),
        };
        let ci = r.conf_int.expect("an interval");
        close(ci.lower, low * scale, 1e-14);
        close(ci.upper, high * scale, 1e-14);
        close(ci.conf_level, 0.9, 0.0);
        assert!(test(alternative, None).conf_int.is_none());
    }
}

#[test]
fn t_tests_in_every_direction_at_every_size() {
    let powers = [0, -1000, 1000, 1019].map(|k| 2f64.powi(k));
    for s in powers {
        let (x, y) = (X.map(|v| v * s), Y.map(|v| v * s));
        let one = |alternative, level| {
            (FIX.t_test_one_sample)(&x, alternative, s, level).expect("a result")
        };
        check_t_test(
            &one,
            [2.32379000772445, 3.0],
            [0.9486359605708005, 0.102728078858399, 0.0513640394291995],
            [
                0.9809104349065085,
                4.019089565093491,
                1.4428405654648913,
                3.5571594345351087,
            ],
            s,
        );
        let r = one(Alternative::Less, None);
        close(r.mean_x, 2.5 * s, 0.0);
        close(r.null_value, s, 0.0);
        assert!(r.mean_y.is_none());

        // The differences -1, 1, 3 and -2 against 1/2.
        let pairs = [2.0, 1.0, 1.0, 5.0].map(|v| v * s);
        let paired = |alternative, level| {
            let kind = TTestKind::Paired;
            (FIX.t_test)(&x, &pairs, kind, alternative, 0.5 * s, level).expect("a result")
        };
        check_t_test(
            &paired,
            [-0.22549380840084865, 3.0],
            [0.41804161290398134, 0.8360832258079627, 0.5819583870960187],
            [
                -2.359122010368431,
                2.859122010368431,
                -1.5657309565512294,
                2.0657309565512296,
            ],
            s,
        );
        let r = paired(Alternative::Less, None);
        close(r.mean_x, 0.25 * s, 0.0);
        close(r.null_value, 0.5 * s, 0.0);
        assert!(r.mean_y.is_none());

        for (kind, [t, df], p, limits) in [
            (
                TTestKind::Student,
                [-3.0550504633038935, 7.0],
                [0.00922576425650794, 0.9907742357434921],
                [
                    -4.360439257400459,
                    -0.6395607425995413,
                    -3.8894277145134306,
                    -1.1105722854865694,
                ],
            ),
            (
                TTestKind::Welch,
                [-3.1333978072025612, 6.980769230769231],
                [0.008294974594663364, 0.9917050254053367],
                [
                    -4.3146729940169815,
                    -0.6853270059830187,
                    -3.855073334117328,
                    -1.144926665882672,
                ],
            ),
        ] {
            let two = |alternative, level| {
                (FIX.t_test)(&x, &y, kind, alternative, 0.5 * s, level).expect("a result")
            };
            check_t_test(&two, [t, df], [p[0], 2.0 * p[0], p[1]], limits, s);
            let r = two(Alternative::Less, None);
            close(r.mean_x, 2.5 * s, 0.0);
            close(r.mean_y.expect("a mean"), 5.0 * s, 0.0);
            close(r.null_value, 0.5 * s, 0.0);
        }
    }
}

/// Every t-test of the two samples, with the error's message in place of a result that is none.
fn t_tests(x: &[f64], y: &[f64], level: Option<f64>) -> Vec<Result<TTestResult, String>> {
    let two = [TTestKind::Student, TTestKind::Welch, TTestKind::Paired];
    let results = two.map(|kind| (FIX.t_test)(x, y, kind, Alternative::TwoSided, 0.0, level));
    let one = (FIX.t_test_one_sample)(x, Alternative::TwoSided, 0.0, level);
    let results = results.into_iter().chain([one]);
    results.map(|r| r.map_err(|e| e.to_string())).collect()
}

#[test]
fn t_tests_of_few_or_infinite_values() {
    // Two values are enough, one is not.
    assert!(t_tests(&X[..2], &Y[..2], None).iter().all(Result::is_ok));
    assert!(t_tests(&X[..1], &Y[..1], None).iter().all(Result::is_err));
    let short = "insufficient data: need at least 2, got 1";
    for r in &t_tests(&X[..2], &Y[..1], None)[..2] {
        assert_eq!(r.as_ref().err().map(String::as_str), Some(short));
    }
    // Pairs need samples of one length, and a level is between 0 and 1.
    assert!(t_tests(&X, &Y, None)[2].is_err());
    for level in [0.0, 1.0, 95.0, NAN] {
        let results = t_tests(&X, &Y[..4], Some(level));
        assert!(results.iter().all(Result::is_err), "{level}");
    }
    // An infinite value leaves no number.
    for r in t_tests(&[1.0, INF, 2.0], &[0.0, 1.0, 5.0], Some(0.9)) {
        let r = r.expect("a result");
        assert!(r.statistic.is_nan() && r.p_value.is_nan());
    }
    // No spread, but a difference.
    for r in t_tests(&[0.3; 3], &[0.1; 3], None) {
        let r = r.expect("a result");
        close(r.statistic, INF, 0.0);
        // Welch's degrees of freedom are 0 / 0.
        close(r.p_value, if r.df.is_nan() { NAN } else { 0.0 }, 0.0);
    }
}

#[test]
fn limits_at_low_levels_and_a_statistic_of_1e155() {
    // Ones and minus ones in turn: the limits are t / sqrt(df) for df = n - 1.
    let levels = [2f64.powi(-10), 0.25, 0.375, 31.0 / 64.0, 0.5, 0.625];
    for (n, limits) in [
        (
            2,
            [
                0.0015339819910886665,
                0.41421356237309505,
                0.6681786379192989,
                0.9520791467009253,
                1.0,
                1.496605762665489,
            ],
        ),
        (
            4,
            [
                0.0007669906947434885,
                0.2016211575409293,
                0.3133837471534515,
                0.424306891851905,
                0.4416107917053284,
                0.6001403404147393,
            ],
        ),
        (
            16,
            [
                0.0003213271187478724,
                0.08379972147669087,
                0.12884792853250938,
                0.17191833657360347,
                0.17846628481770727,
                0.23608275230560624,
            ],
        ),
        (
            202,
            [
                8.643750596913767e-5,
                0.02250590714074955,
                0.03452881724678707,
                0.04593606916501469,
                0.04766107005086936,
                0.06271387799833505,
            ],
        ),
    ] {
        let x: Vec<f64> = (0..n)
            .map(|i| if i % 2 == 0 { 1.0 } else { -1.0 })
            .collect();
        for (level, limit) in levels.into_iter().zip(limits) {
            let r = (FIX.t_test_one_sample)(&x, Alternative::TwoSided, 0.0, Some(level));
            let ci = r.expect("a result").conf_int.expect("an interval");
            close(ci.lower, -limit, 3e-15);
            close(ci.upper, limit, 3e-15);
        }
    }
    // One degree of freedom: p = (2 / pi) atan(1 / |t|).
    let r = (FIX.t_test_one_sample)(&[1.0, 2.0], Alternative::TwoSided, 1e155, None);
    let r = r.expect("a result");
    close(r.statistic, -2e155, 1e-15);
    close(r.p_value, 3.1830988618379067e-156, 1e-13);
}

#[test]
fn values_next_to_the_largest_double() {
    // Differences of 3e308, which no double holds: the values are taken a quarter as large.
    let big = 1.5e308;
    let (x, y) = ([-big, big, -big, 0.8 * big], [big, 0.5 * big, -big, big]);
    let unit = |v: [f64; 4]| v.map(|v| v / big);
    for (a, b) in t_tests(&x, &y, None)
        .iter()
        .zip(t_tests(&unit(x), &unit(y), None))
    {
        let (a, b) = (a.as_ref().expect("a result"), b.expect("a result"));
        close(a.statistic, b.statistic, 1e-15);
        close(a.p_value, b.p_value, 1e-15);
        close(a.mean_x, b.mean_x * big, 1e-15);
    }
    let test = FIX.t_test_one_sample;
    let far = test(
        &[1e308, 1.1e308, 1.3e308],
        Alternative::TwoSided,
        -big,
        None,
    )
    .expect("a result");
    let near = test(&[1.0, 1.1, 1.3], Alternative::TwoSided, -1.5, None).expect("a result");
    close(far.statistic, near.statistic, 3e-15);
    let (r, s) = (FIX.pearson)(&x, &y, None)
        .and_then(|r| Ok((r, (FIX.pearson)(&unit(x), &unit(y), None)?)))
        .expect("a result");
    close(r.estimate, s.estimate, 1e-15);
    close(r.statistic, s.statistic, 1e-15);
}

#[test]
fn correlations_of_few_pairs_and_their_intervals() {
    let y = [2.0, 1.0, 4.0, 3.0, 6.0];
    let x = [1.0, 2.0, 3.0, 4.0, 5.0];
    let r = (FIX.pearson)(&x, &y, Some(0.95)).expect("a result");
    close(r.statistic, 2.5, 1e-15);
    assert_eq!((r.df.map(f64::to_bits), r.n), (Some(3f64.to_bits()), 5));
    let ranks = (FIX.spearman)(&x, &[20.0, 10.0, 40.0, 30.0, 60.0], Some(0.95)).expect("a result");
    close(ranks.estimate, 0.8, 1e-15);
    close(ranks.statistic, 2.309401076758503, 1e-15);
    // (x, y, z) of 3 pairs: an infinite margin, or none on a line.
    for (y, limits) in [
        ([1.0, 3.0, 2.0], (-1.0, 1.0)),
        ([2.0, 4.0, 6.0], (1.0, 1.0)),
        ([6.0, 4.0, 2.0], (-1.0, -1.0)),
    ] {
        for test in [FIX.pearson, FIX.spearman] {
            let ci = test(&[1.0, 2.0, 3.0], &y, Some(0.95))
                .expect("a result")
                .conf_int;
            let ci = ci.expect("an interval");
            assert_eq!((ci.lower, ci.upper), limits);
            close(ci.conf_level, 0.95, 0.0);
        }
    }
    for test in [FIX.pearson, FIX.spearman] {
        // No such level.
        let ci = test(&x, &y, Some(95.0)).expect("a result").conf_int;
        assert!(ci.is_some_and(|ci| ci.lower.is_nan() && ci.upper.is_nan()));
        // No correlation, no interval.
        let r = test(&x, &[0.1; 5], Some(0.95)).expect("a result");
        assert!(r.estimate.is_nan() && r.statistic.is_nan() && r.conf_int.is_none());
        assert!(test(&x, &y, None).expect("a result").conf_int.is_none());
        assert!(test(&x[..2], &y[..2], None).is_err());
        assert!(test(&x, &y[..4], None).is_err());
    }
}

#[test]
fn kendall_in_every_variant() {
    use KendallVariant::{TauA, TauB, TauC};
    // 8 pairs concordant, 1 discordant, 2 tied in x and 4 in y.
    let (x, y) = (
        [1.0, 2.0, 2.0, 3.0, 4.0, 5.0],
        [1.0, 1.0, 2.0, 2.0, 4.0, 3.0],
    );
    let (x2, y2) = (x.map(|v| -v), y);
    for variant in [TauA, TauB, TauC] {
        for (x, y) in [(x, y), (x2, y2), (y, x)] {
            let (a, b) = (
                (FIX.kendall)(&x, &y, variant),
                (RELEASE.kendall)(&x, &y, variant),
            );
            let (a, b) = (a.expect("a result"), b.expect("a result"));
            close(a.estimate, b.estimate, 1e-15);
            close(a.statistic, b.statistic, 1e-15);
            close(a.p_value, b.p_value, 1e-9);
        }
        for (x, y) in [([7.0; 6], y), (x, [7.0; 6]), ([7.0; 6], [0.1; 6])] {
            let r = (FIX.kendall)(&x, &y, variant).expect("a result");
            assert!(r.statistic.is_nan() && r.p_value.is_nan());
            close(r.estimate, if variant == TauA { 0.0 } else { NAN }, 0.0);
        }
    }
    // Constant, where the rounded variance is above 0.
    let (x, y) = ([0.1; 4], [5.0, 5.0, 5.0, 7.0]);
    for (x, y) in [(&x, &y), (&y, &x)] {
        let r = (FIX.kendall)(x, y, TauB).expect("a result");
        assert!(r.statistic.is_nan() && r.p_value.is_nan());
    }
    // Three pairs, the fewest.
    let r = (FIX.kendall)(&[1.0, 2.0, 3.0], &[1.0, 3.0, 2.0], TauA).expect("a result");
    close(r.estimate, 1.0 / 3.0, 1e-16);
}

#[test]
fn chisq_test_gives_its_table() {
    let table = [vec![10, 20, 30], vec![30, 40, 20]];
    for correction in [false, true] {
        let [a, b] =
            [&FIX, &RELEASE].map(|c| (c.chisq_test)(&table, correction).expect("a result"));
        assert_eq!((a.expected, a.df, a.method), (b.expected, b.df, b.method));
        let (a, b) = (
            a.residuals.expect("residuals"),
            b.residuals.expect("residuals"),
        );
        for (a, b) in a.iter().flatten().zip(b.iter().flatten()) {
            close(*a, *b, 1e-14);
        }
    }
    let r = (FIX.chisq_test)(&[vec![3, 0], vec![5, 0]], false).expect("a result");
    assert!(r.statistic.is_nan() && r.p_value.is_nan());
    for bad in [
        vec![],
        vec![vec![1, 2]],
        vec![vec![1], vec![2]],
        vec![vec![1, 2], vec![3]],
    ] {
        assert!((FIX.chisq_test)(&bad, false).is_err());
    }
}

/// The samples 0, 1, 2, ... of `n` values times `step`, from `start` on.
#[expect(clippy::cast_precision_loss)]
fn steps(n: usize, step: f64, start: f64) -> Vec<f64> {
    (0..n).map(|i| start + step * i as f64).collect()
}

/// Every number of a rank test: the statistic, the p-value, the estimate, the limits and the shift.
fn rank_sum(c: &Calls, x: &[f64], y: &[f64], how: (bool, bool), mu: Option<f64>) -> Vec<f64> {
    let mut all = Vec::new();
    for alternative in ALTERNATIVES {
        for level in [None, Some(0.9)] {
            let r =
                (c.mann_whitney_u)(x, y, alternative, how.0, how.1, level, mu).expect("a result");
            all.extend([r.statistic, r.p_value, r.null_value]);
            all.push(r.estimate.unwrap_or(NAN));
            let ci = r.conf_int.map(|ci| [ci.lower, ci.upper, ci.conf_level]);
            all.extend(ci.unwrap_or([NAN; 3]));
        }
    }
    all
}

/// The same for the signed-rank test.
fn signed_rank(c: &Calls, x: &[f64], y: &[f64], how: (bool, bool), mu: Option<f64>) -> Vec<f64> {
    let mut all = Vec::new();
    for alternative in ALTERNATIVES {
        for level in [None, Some(0.9)] {
            let r = (c.wilcoxon_signed_rank)(x, y, alternative, how.0, how.1, level, mu);
            let r = r.expect("a result");
            all.extend([r.statistic, r.p_value, r.null_value]);
            all.push(r.estimate.unwrap_or(NAN));
            let ci = r.conf_int.map(|ci| [ci.lower, ci.upper, ci.conf_level]);
            all.extend(ci.unwrap_or([NAN; 3]));
        }
    }
    all
}

/// The patch changes no more than the last digits of the normal tail, which the release has to 1e-10.
#[test]
fn rank_tests_keep_what_the_patch_does_not_change() {
    let (x, y) = (steps(7, 1.5, 0.3), steps(9, 1.1, 2.0));
    let tied = [1.0, 2.0, 2.0, 5.0, 3.0, 7.0, 3.0];
    // (1, 4) and (2, 3): U and V are their means.
    let even = ([1.0, 4.0], [2.0, 3.0]);
    for how in [(false, true), (false, false), (true, false)] {
        for mu in [None, Some(1.5)] {
            for (x, y) in [(&x[..], &y[..]), (&y, &x), (&tied, &x), (&even.0, &even.1)] {
                let [a, b] = [&FIX, &RELEASE].map(|c| rank_sum(c, x, y, how, mu));
                for (a, b) in a.iter().zip(&b) {
                    close(*a, *b, 2e-10);
                }
                let n = x.len().min(y.len());
                if n == 2 && mu.is_some() {
                    // Tied only before the shift, which the stand-in for the exact interval does not take.
                    continue;
                }
                let [a, b] = [&FIX, &RELEASE].map(|c| signed_rank(c, &x[..n], &y[..n], how, mu));
                for (a, b) in a.iter().zip(&b) {
                    close(*a, *b, 2e-10);
                }
            }
        }
    }
}

#[test]
fn rank_tests_take_the_exact_distribution_up_to_the_same_sizes() {
    let p = |c: &Calls, nx, ny| {
        let (x, y) = (steps(nx, 1.0, 0.0), steps(ny, 1.0, 8.5));
        let test = c.mann_whitney_u;
        let r = test(&x, &y, Alternative::Less, false, true, None, None);
        r.expect("a result").p_value
    };
    // 10,000 pairs, and 10,001, where the release and the fix turn to the normal approximation.
    for (nx, ny, exact) in [(40, 250, true), (73, 137, false)] {
        let (a, b) = (p(&FIX, nx, ny), p(&RELEASE, nx, ny));
        close(a, b, 1e-9);
        assert_eq!(a.to_bits() == b.to_bits(), exact, "{nx} x {ny}");
    }
    for (n, exact) in [(300, true), (301, false)] {
        let (x, zeros) = (steps(n, 1.0, -139.75), vec![0.0; n]);
        let [a, b] = [&FIX, &RELEASE].map(|c| {
            let test = c.wilcoxon_signed_rank;
            let r = test(&x, &zeros, Alternative::Less, false, true, None, None);
            r.expect("a result").p_value
        });
        close(a, b, 1e-9);
        assert_eq!(a.to_bits() == b.to_bits(), exact, "{n}");
    }
}

#[test]
fn rank_tests_without_a_result() {
    let none: [f64; 0] = [];
    let (u, v) = (FIX.mann_whitney_u, FIX.wilcoxon_signed_rank);
    let side = Alternative::TwoSided;
    for (x, y) in [
        (&X[..], &none[..]),
        (&none, &X),
        (&none, &none),
        (&X[..1], &[NAN]),
        (&[NAN], &X[..1]),
    ] {
        assert!(u(x, y, side, false, false, None, None).is_err());
        assert!(v(x, y, side, false, false, None, None).is_err());
    }
    assert!(v(&X, &Y, side, false, false, None, None).is_err());
    // Infinity less infinity is no difference.
    assert!(v(&[INF], &[INF], side, false, false, None, None).is_err());
    for mu in [NAN, INF] {
        assert!(u(&X, &Y, side, false, false, None, Some(mu)).is_err());
        assert!(v(&X, &Y[..4], side, false, false, None, Some(mu)).is_err());
    }
    for level in [0.0, 1.0, NAN] {
        assert!(u(&X, &Y, side, false, false, Some(level), None).is_err());
        assert!(v(&X, &Y[..4], side, false, false, Some(level), None).is_err());
    }
    // No difference: W+ = 0 for certain, but 0 / 0 in the normal approximation.
    let r = v(&X, &X, side, false, true, None, None).expect("a result");
    assert_eq!((r.statistic, r.p_value, r.estimate), (0.0, 1.0, None));
    let r = v(&X, &X, side, false, false, Some(0.9), None).expect("a result");
    assert!(r.statistic.is_nan() && r.p_value.is_nan() && r.conf_int.is_none());
}

#[test]
fn studentized_ranges_in_both_tails() {
    for (q, k, df, ranges, lower, upper) in [
        (3.5, 3.0, 10.0, 1.0, 0.9228966891615882, 0.07710331083841182),
        (3.5, 3.0, 10.0, 2.0, 0.8599801292856902, 0.14001987071430974),
        (
            0.01,
            4.0,
            7.5,
            1.0,
            1.3921050080903182e-07,
            0.9999998607894992,
        ),
        (2.0, 3.0, 0.7, 3.0, 0.23212516504248984, 0.7678748349575102),
        (
            6.0,
            20.0,
            200.0,
            1.0,
            0.9947898083669655,
            0.005210191633034472,
        ),
        (0.5, 2.0, 40.0, 2.0, 0.07620477317355252, 0.9237952268264474),
        (
            12.0,
            5.0,
            60.0,
            7.0,
            0.9999999994897701,
            5.102298864573564e-10,
        ),
        (
            1e6,
            3.0,
            2.0,
            1.0,
            0.999999999996346,
            3.6539866862519335e-12,
        ),
        (3.0, 4.0, INF, 1.0, 0.8537285189523403, 0.14627148104765972),
        (3.0, 4.0, INF, 3.0, 0.6222420663891459, 0.3777579336108541),
        (
            0.01,
            4.0,
            INF,
            1.0,
            1.2698489088425125e-07,
            0.9999998730151091,
        ),
    ] {
        close((FIX.ptukey)(q, k, df, ranges, true), lower, 1e-13);
        close((FIX.ptukey)(q, k, df, ranges, false), upper, 1e-13);
        // Back from the smaller tail, which determines q.
        let (p, lower_tail) = if lower < 0.5 {
            (lower, true)
        } else {
            (upper, false)
        };
        close((FIX.qtukey)(p, k, df, ranges, lower_tail), q, 1e-12);
    }
    // Too small for a double at s = 1, not at the larger s that matter.
    let p = (FIX.ptukey)(0.9, 1000.0, 5.0, 1.0, true);
    close(p, 4.7797924454509995e-34, 1e-13);
    // Far out the tail falls as q^-df.
    let far = |q| (FIX.ptukey)(q, 3.0, 2.0, 1.0, false);
    for (q, power) in [(1e99, 1e-186), (1e100, 1e-188), (1e120, 1e-228)] {
        close(far(q), 3.6539866862519335e-12 * power, 1e-11);
    }
    close((FIX.ptukey)(1e120, 3.0, 2.0, 1.0, true), 1.0, 1e-15);
}

#[test]
fn studentized_ranges_at_the_ends() {
    let p = FIX.ptukey;
    for (q, lower) in [(0.0, 0.0), (-1.0, 0.0), (INF, 1.0), (NAN, NAN)] {
        close(p(q, 3.0, 10.0, 1.0, true), lower, 0.0);
        close(p(q, 3.0, 10.0, 1.0, false), 1.0 - lower, 0.0);
    }
    let q = FIX.qtukey;
    for (level, lower_tail, expected) in [
        (0.0, true, 0.0),
        (1.0, true, INF),
        (0.0, false, INF),
        (1.0, false, 0.0),
        (-0.1, true, NAN),
        (1.1, true, NAN),
        (NAN, true, NAN),
    ] {
        close(q(level, 3.0, 10.0, 1.0, lower_tail), expected, 0.0);
    }
    for (k, df, ranges) in [
        (1.9, 10.0, 1.0),
        (3.0, 0.0, 1.0),
        (3.0, 10.0, 0.9),
        (NAN, 10.0, 1.0),
        (3.0, NAN, 1.0),
        (3.0, 10.0, NAN),
    ] {
        assert!(p(1.0, k, df, ranges, true).is_nan() && q(0.5, k, df, ranges, true).is_nan());
    }
    // Two means and one degree of freedom: q = 2 sqrt(2) / (pi p), up to the largest double and beyond.
    for level in [1e-200, 1e-300, 1e-308, 5.1e-309] {
        let expected = 2.0 * SQRT_2 * FRAC_1_PI / level;
        close(q(level, 2.0, 1.0, 1.0, false), expected, 1e-12);
    }
    for level in [5e-309, 1e-310, 5e-324] {
        close(q(level, 2.0, 1.0, 1.0, false), INF, 0.0);
    }
    // A tail with few digits left still ends the search.
    let x = q(1e-323, 2.0, 5.0, 1.0, false);
    assert!(x.is_finite() && p(x, 2.0, 5.0, 1.0, false) <= 2e-323);
    // Levels down to the smallest double, and the tail back from the quantile.
    for (level, k, df) in [
        (1e-200, 3.0, 20.0),
        (1e-300, 40.0, 1e5),
        (1e-300, 1000.0, 5.0),
        (1e-12, 2.0, 0.5),
    ] {
        for lower_tail in [true, false] {
            let x = q(level, k, df, 1.0, lower_tail);
            close(p(x, k, df, 1.0, lower_tail), level, 1e-10);
        }
    }
    let smallest = f64::from_bits(1);
    for lower_tail in [true, false] {
        let x = q(smallest, 3.0, 20.0, 1.0, lower_tail);
        let (near, tail) = (
            if lower_tail { 2.0 } else { 0.5 },
            p(x, 3.0, 20.0, 1.0, lower_tail),
        );
        assert!(tail <= 3.0 * smallest, "{x:e}: {tail:e}");
        assert!(p(near * x, 3.0, 20.0, 1.0, lower_tail) > tail);
    }
}
