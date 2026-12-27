//! The correlations and the regression line of `scirs2_stats_fix` where the datasets do not go: the
//! inputs that are refused, single precision, the ends of the number range, and ordinary data,
//! where the release's coefficients are right and must not change.

use scirs2_core::ndarray::{Array1, Array2, array};
use scirs2_stats as release;
use scirs2_stats::error::StatsResult;
use scirs2_stats_fix::correlation::{
    kendall_tau, kendalltau, partial_corr, partial_corrr, pearson_r, pearsonr, point_biserial,
    point_biserialr, spearman_r, spearmanr,
};
use scirs2_stats_fix::distributions::student_t::StudentT;
use scirs2_stats_fix::regression::linear::linregress;

type Pair = StatsResult<(f64, f64)>;

fn close(got: f64, want: f64, limit: f64) {
    assert!(
        (got - want).abs() <= limit * want.abs(),
        "{got:e} is not {want:e}"
    );
}

fn close_pair(got: Pair, want: (f64, f64)) {
    let got = got.expect("a coefficient");
    close(got.0, want.0, 1e-14);
    close(got.1, want.1, 1e-13);
}

/// The error's text; a value is a failure.
fn refusal<T: std::fmt::Debug>(r: StatsResult<T>) -> String {
    r.expect_err("an error").to_string()
}

const SIDES: [&str; 3] = ["two-sided", "less", "greater"];

/// Every function refuses what the release refuses, in the same words.
#[test]
fn the_same_inputs_are_refused() {
    let (none, one, two) = (array![], array![1.0], array![0.0, 1.0]);
    let five = array![0.0, 1.0, 1.0, 0.0, 1.0];
    let constant = array![1.0, 1.0, 1.0, 1.0, 1.0];
    let other = array![2.0, 1.0, 4.0, 3.0, 7.0];
    let control = Array2::from_shape_fn((5, 1), |(i, _)| [3.0, 1.0, 4.0, 1.0, 5.0][i]);
    let pairs = [
        (&none, &five),
        (&five, &none),
        (&two, &five),
        (&constant, &other),
        (&other, &constant),
        (&other, &five),
    ];
    let mut refused = 0;
    for (x, y) in pairs {
        for side in ["two-sided", "both"] {
            let tests: [(Pair, Pair); 6] = [
                (release::pearsonr(x, y, side), pearsonr(x, y, side)),
                (release::spearmanr(x, y, side), spearmanr(x, y, side)),
                (
                    release::kendalltau(x, y, "b", side),
                    kendalltau(x, y, "b", side),
                ),
                (
                    release::kendalltau(x, y, "a", side),
                    kendalltau(x, y, "a", side),
                ),
                (
                    release::point_biserialr(x, y, side),
                    point_biserialr(x, y, side),
                ),
                (
                    release::partial_corrr(x, y, &control, side),
                    partial_corrr(x, y, &control, side),
                ),
            ];
            for (i, (release, fix)) in tests.into_iter().enumerate() {
                if side == "both" {
                    assert!(fix.is_err(), "{i}: {x} {y}");
                    continue;
                }
                assert_eq!(release.is_err(), fix.is_err(), "{i}: {x} {y}");
                if fix.is_err() {
                    refused += 1;
                    assert_eq!(refusal(release), refusal(fix), "{i}: {x} {y}");
                }
            }
        }
        let coefficients = [
            (release::pearson_r(x, y), pearson_r(x, y)),
            (release::spearman_r(x, y), spearman_r(x, y)),
            (release::kendall_tau(x, y, "b"), kendall_tau(x, y, "b")),
            (release::point_biserial(x, y), point_biserial(x, y)),
            (
                release::partial_corr(x, y, &control),
                partial_corr(x, y, &control),
            ),
        ];
        for (i, (release, fix)) in coefficients.into_iter().enumerate() {
            assert_eq!(release.is_err(), fix.is_err(), "{i}: {x} {y}");
            if fix.is_err() {
                refused += 1;
                assert_eq!(refusal(release), refusal(fix), "{i}: {x} {y}");
            }
        }
        let lines = (
            release::linregress(&x.view(), &y.view()),
            linregress(&x.view(), &y.view()),
        );
        assert_eq!(lines.0.is_err(), lines.1.is_err(), "{x} {y}");
        if lines.1.is_err() {
            refused += 1;
            assert_eq!(refusal(lines.0), refusal(lines.1));
        }
    }
    assert_eq!(refused, 62);
    // One pair, and a control of another length.
    let single = release::pearsonr(&one, &one, "less");
    assert_eq!(refusal(pearsonr(&one, &one, "less")), refusal(single));
    let single = release::linregress(&one.view(), &one.view());
    assert_eq!(
        refusal(linregress(&one.view(), &one.view())),
        refusal(single)
    );
    let short = Array2::from_elem((4, 1), 1.0);
    assert_eq!(
        refusal(partial_corr(&five, &other, &short)),
        refusal(release::partial_corr(&five, &other, &short))
    );
    // Controls that explain each other, or x.
    let twice = Array2::from_shape_fn((5, 2), |(i, j)| control[[i, 0]] * [1.0, 3.0][j] + 0.1);
    assert!(refusal(partial_corr(&five, &other, &twice)).contains("singular"));
    let explained = control.column(0).to_owned() * 0.3 + 1e3;
    assert!(refusal(partial_corr(&explained, &other, &control)).contains("zero variance"));
    // All values tied in one sample, for tau-c too.
    assert!(refusal(kendall_tau(&constant, &other, "c")).contains("tau-c"));
    assert!(refusal(kendall_tau(&other, &constant, "c")).contains("tau-c"));
}

/// `count` numbers from -2 to 2 by a linear congruential generator (Lehmer, 48271 mod 2^31 - 1).
fn decimals(count: usize, seed: usize) -> Array1<f64> {
    let mut state = 1 + seed as u64;
    let mut next = || {
        state = state * 48271 % 2_147_483_647;
        state
    };
    for _ in 0..9 {
        next();
    }
    #[expect(clippy::cast_precision_loss)]
    (0..count)
        .map(|_| (next() % 4001) as f64 / 1000.0 - 2.0)
        .collect()
}

/// On ordinary data the coefficients are the release's to the last bit or two, and the
/// p-values where the release has them right.
#[test]
fn ordinary_coefficients_do_not_change() {
    for n in 4..60 {
        for seed in 1..6 {
            let (x, y) = (decimals(n, seed), decimals(n, seed + 7));
            let same = |fix: StatsResult<f64>, release: StatsResult<f64>| {
                let (fix, release) = (fix.expect("a value"), release.expect("a value"));
                assert!((fix - release).abs() <= 5e-16, "{fix} {release}");
            };
            same(pearson_r(&x, &y), release::pearson_r(&x, &y));
            same(spearman_r(&x, &y), release::spearman_r(&x, &y));
            same(kendall_tau(&x, &y, "b"), release::kendall_tau(&x, &y, "b"));
            let line = release::linregress(&x.view(), &y.view()).expect("a line");
            let fix = linregress(&x.view(), &y.view()).expect("a line");
            assert!((fix.0 - line.0).abs() < 1e-14 * (1.0 + line.0.abs()));
            assert!((fix.1 - line.1).abs() < 1e-14 * (1.0 + line.1.abs()));
            close(fix.3, line.3, 1e-11);
            close(fix.4, line.4, 1e-13);
            // Two controls.
            let z = Array2::from_shape_fn((n, 2), |(i, j)| decimals(n, seed + 20 + j)[i]);
            let (r, p) = partial_corrr(&x, &y, &z, "two-sided").expect("a value");
            let (release_r, release_p) =
                release::partial_corrr(&x, &y, &z, "two-sided").expect("a value");
            if n > 6 {
                assert!((r - release_r).abs() < 1e-12, "{r} {release_r}");
                assert!((p - release_p).abs() < 1e-11, "{p} {release_p}");
            }
        }
    }
}

/// Two pairs lie on a line, and leave no degree of freedom.
#[test]
fn two_pairs_have_no_test() {
    let (x, y) = (array![1.0, 2.0], array![5.0, 3.0]);
    for side in SIDES {
        assert_eq!(pearsonr(&x, &y, side).expect("r"), (-1.0, 1.0));
        assert_eq!(spearmanr(&x, &y, side).expect("rho"), (-1.0, 1.0));
        assert_eq!(
            point_biserialr(&(&x - 1.0), &y, side).expect("r"),
            (-1.0, 1.0)
        );
    }
    let (slope, intercept, r, p, error): (f64, f64, f64, f64, f64) =
        linregress(&x.view(), &y.view()).expect("a line");
    assert_eq!((slope, intercept, r, p), (-2.0, 7.0, -1.0, 1.0));
    assert!(error.is_nan());
    // Three pairs and one control.
    let (x, y) = (array![1.0, 2.0, 4.0], array![2.0, 1.0, 1.0]);
    let z = array![[1.0], [0.0], [1.0]];
    let (r, p) = partial_corrr(&x, &y, &z, "two-sided").expect("r");
    close(r, -1.0, 1e-15);
    assert_eq!(p.to_bits(), 1f64.to_bits());
}

/// The whole range of doubles: differences beyond the largest double, subnormal numbers, and
/// both at once give what the same numbers of size 1 give.
#[test]
fn the_ends_of_the_number_range() {
    let x = array![-7.0, -2.0, 1.0, 4.0, 7.0];
    let y = array![3.0, 1.0, -6.0, 7.0, 7.0];
    let want = pearsonr(&x, &y, "two-sided").expect("r");
    let (slope, intercept, _, _, error) = linregress(&x.view(), &y.view()).expect("a line");
    // 2^1021 and 2^-1074; 7 times the first is 1.6e308.
    let (large, small) = (2f64.powi(1021), f64::from_bits(1));
    for (s, t) in [
        (large, large),
        (small, small),
        (large, small),
        (small, large),
    ] {
        let (x, y) = (&x * s, &y * t);
        close_pair(pearsonr(&x, &y, "two-sided"), want);
        close(pearson_r(&x, &y).expect("r"), want.0, 1e-14);
        let fit = linregress(&x.view(), &y.view()).expect("a line");
        close_pair(Ok((fit.2, fit.3)), want);
        if s.to_bits() == t.to_bits() {
            close(fit.0, slope, 1e-14);
            close(fit.4, error, 1e-14);
        }
        if t > 1.0 {
            close(fit.1, intercept * t, 1e-14);
        }
    }
    // Next to a constant: one value a rounding step away.
    let step = array![1.0, 1.0, 1.0 + f64::EPSILON, 1.0, 1.0];
    let unit = array![0.0, 0.0, 1.0, 0.0, 0.0];
    let want = pearsonr(&unit, &y, "less").expect("r");
    close_pair(pearsonr(&step, &y, "less"), want);
    close(pearson_r(&step, &y).expect("r"), want.0, 1e-14);
}

/// A sample that is not finite gives NaN, not a coefficient.
#[test]
fn not_a_number() {
    let y = array![3.0, 1.0, -6.0, 7.0];
    for bad in [f64::NAN, f64::INFINITY] {
        let x = array![1.0, bad, 2.0, 4.0];
        for (r, p) in [pearsonr(&x, &y, "less"), pearsonr(&y, &x, "two-sided")].map(Result::unwrap)
        {
            assert!(r.is_nan() && p.is_nan());
        }
        assert!(pearson_r(&x, &y).expect("NaN").is_nan());
        assert!(linregress(&x.view(), &y.view()).expect("NaN").0.is_nan());
    }
}

/// Single precision goes through the same code.
#[test]
fn single_precision() {
    let x = array![1.0_f32, 2.0, 3.0, 4.0, 5.0];
    let y = array![2.0_f32, 1.0, 4.0, 3.0, 7.0];
    let (r, p) = pearsonr(&(&x * 1e-30), &(&y * 1e30), "two-sided").expect("r");
    assert!((r - 0.824_163_4).abs() < 1e-6 && (p - 0.086_138_63).abs() < 1e-7);
    // Rounded to single precision, a line is one to 1e-7 only.
    let z = Array2::from_shape_fn((5, 1), |(i, _)| [0.3_f32, 0.1, 0.4, 0.1, 0.5][i]);
    let line = z.column(0).to_owned() * 3.3 + 0.7;
    assert!(partial_corr(&line, &y, &z).is_err());
    let t = StudentT::new(5.0_f32, 0.0, 1.0).expect("a distribution");
    assert!((t.sf(2.0) - 0.050_969_74).abs() < 1e-8 && (t.cdf(2.0) - 0.949_030_3).abs() < 1e-7);
}

/// Location and scale, the ends, and what `StudentT::new` refuses.
#[test]
fn student_t_shifts_and_ends() {
    let t = StudentT::new(3.0, 1.0, 2.0).expect("a distribution");
    let unit = StudentT::new(3.0, 0.0, 1.0).expect("a distribution");
    for x in [-9.0, -0.5, 1.0, 1.5, 30.0] {
        let y = (x - 1.0) / 2.0;
        assert_eq!((t.cdf(x), t.sf(x)), (unit.cdf(y), unit.sf(y)));
        assert_eq!((unit.cdf(-x), unit.sf(-x)), (unit.sf(x), unit.cdf(x)));
    }
    assert_eq!((t.cdf(1.0), t.sf(1.0)), (0.5, 0.5));
    let (low, high) = (f64::NEG_INFINITY, f64::INFINITY);
    assert_eq!((t.cdf(low), t.sf(low)), (0.0, 1.0));
    assert_eq!((t.cdf(high), t.sf(high)), (1.0, 0.0));
    assert!(t.cdf(f64::NAN).is_nan() && t.sf(f64::NAN).is_nan());
    for (df, scale) in [(0.0, 1.0), (-1.0, 1.0), (1.0, 0.0), (1.0, -1.0)] {
        let fix = StudentT::new(df, 0.0, scale).map(|_| ());
        let release = release::distributions::StudentT::new(df, 0.0, scale).map(|_| ());
        assert_eq!(refusal(fix), refusal(release));
    }
}

/// Points on a line but for the rounding of `y`: the residuals are near 1e-17, and 1 - r^2 near
/// 1e-33. Reference values: mpmath with 80 digits, from the exact values of the doubles.
#[test]
fn rounded_points_of_a_line() {
    let x = Array1::from_iter((1..8).map(f64::from));
    for (y, slope, p, error) in [
        (
            x.mapv(|v| 0.3 * v),
            0.3,
            1.1042025657760642e-80,
            1.698518309382208e-17,
        ),
        (
            x.mapv(|v| v / 3.0 - 1.0),
            0.33333333333333337,
            6.287852836692953e-82,
            1.0639432085345455e-17,
        ),
    ] {
        let fit = linregress(&x.view(), &y.view()).expect("a line");
        close(fit.0, slope, 2e-16);
        close(fit.3, p, 1e-13);
        close(fit.4, error, 1e-13);
        close(pearsonr(&x, &y, "two-sided").expect("r").1, p, 1e-13);
    }
    // Exact points of lines through 0, far from it, with slopes that are not doubles.
    for (count, rise) in (1..40).flat_map(|rise| [(6, rise), (1000, rise)]) {
        let steps = Array1::from_iter((0..count).map(|i| 1e9 + f64::from(i * i)));
        let rise = f64::from(rise);
        let (x, y) = (&steps * 41.0, &steps * rise);
        let fit = linregress(&x.view(), &y.view()).expect("a line");
        assert_eq!((fit.0, fit.1, fit.3, fit.4), (rise / 41.0, 0.0, 0.0, 0.0));
        close(fit.2, 1.0, 3e-16);
    }
}

/// A long sample far from 0, whose sum is rounded so often that its mean is off by many times
/// the spread. The coefficient is that of the whole numbers `steps`, which do not depend on it.
#[test]
fn long_samples_far_from_zero() {
    let steps = |m: usize| Array1::from_iter((0..1000).map(|i| if i % m == 0 { 2.0 } else { 0.0 }));
    let (x, y) = (steps(7), steps(7) + steps(5));
    for offset in [0.0, 1e15, 3_333_333_333_333_333.0] {
        let (x, y) = (&x + offset, &y + offset);
        close(pearson_r(&x, &y).expect("r"), 0.6597984041831128, 1e-14);
    }
}

/// What a control leaves is compared with the rounding of the values: more than that counts far
/// from 0 too, and no more than that is nothing.
#[test]
fn controls_far_from_zero() {
    let sample = |n, seed| decimals(n, seed).mapv(|v| (v * 32.0).round() / 32.0);
    let control = |v: &Array1<f64>| v.clone().insert_axis(scirs2_core::ndarray::Axis(1));
    let (x, y, z) = (sample(900, 1), sample(900, 2), sample(900, 3));
    let want = partial_corr(&x, &y, &control(&z)).expect("r");
    let far = |v: &Array1<f64>| v + 2e14;
    let got = partial_corr(&far(&x), &far(&y), &control(&far(&z))).expect("r");
    close(got, want, 1e-12);
    // Three times the control, rounded to a multiple of 1/512 far from 0.
    let (x, y) = (decimals(10_000, 1), decimals(10_000, 2));
    let tripled = x.mapv(|v| 3.0 * v + 1e13);
    let result = partial_corr(&tripled, &y, &control(&x.mapv(|v| v + 1e13)));
    let text = refusal(result);
    assert!(text.contains("zero variance"), "{text}");
}

/// Two pairs: the variance of Kendall's score is 1.
#[test]
fn kendall_of_two_pairs() {
    let (x, y) = (array![1.0, 2.0], array![5.0, 3.0]);
    close_pair(
        kendalltau(&x, &y, "b", "two-sided"),
        (-1.0, 0.31731050786291415),
    );
    close_pair(kendalltau(&x, &y, "b", "less"), (-1.0, 0.15865525393145707));
}

/// From 30 degrees of freedom up an expansion gives the tail; next to 30 its last terms count.
/// Reference values: mpmath with 50 digits.
#[test]
fn student_t_where_the_expansion_starts() {
    for (df, t, want) in [
        (30.0, 0.5, 0.31036150244256366),
        (30.0, 1.0, 0.16265430771301495),
        (30.0, 3.0, 0.002694982032825973),
        (30.0, 5.0, 1.1648342733503898e-05),
        (31.0, 0.5, 0.31030297562385944),
        (31.0, 1.0, 0.16252636636176673),
        (31.0, 3.0, 0.002644373344495676),
        (40.0, 0.5, 0.309907367616724),
        (40.0, 1.0, 0.16166090587414544),
    ] {
        let dist = StudentT::new(df, 0.0, 1.0).expect("a distribution");
        close(dist.sf(t), want, 3e-15);
    }
    // The square of t is infinite: 1 / (pi t) for one degree of freedom, and 0 for many.
    let sf = |df, t| StudentT::new(df, 0.0, 1.0).expect("a distribution").sf(t);
    close(sf(1.0, 1e200), 1e-200 / std::f64::consts::PI, 5e-14);
    assert_eq!((sf(1e12, 1e155), sf(1e12, 1e157)), (0.0, 0.0));
}
