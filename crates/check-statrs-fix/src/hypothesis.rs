//! The tests, functions and densities of patch section 16 off the reference grids: values from
//! mpmath (the reference generator's functions, 50 digits), the ends of the ranges, the errors and
//! the NaN policies.

#![expect(clippy::float_cmp, reason = "these results are exact")]

use std::f64::consts::{LN_2, PI};

use statrs::density::DensityError;
use statrs::distribution::HypergeometricError;
use statrs::stats_tests::f_oneway::{FOneWayTestError, f_oneway as up_f_oneway};
use statrs::stats_tests::fisher::FishersExactTestError;
use statrs::stats_tests::ks_test::KSTestError;
use statrs::stats_tests::{Alternative, NaNPolicy};
use statrs_fix::density::{kde::kde_pdf, knn::knn_pdf};
use statrs_fix::distribution::{ContinuousCDF as _, Exp, Normal, Uniform};
use statrs_fix::function::gamma::{gamma, ln_gamma};
use statrs_fix::stats_tests::anderson_darling::anderson_darling;
use statrs_fix::stats_tests::f_oneway::f_oneway;
use statrs_fix::stats_tests::fisher::{fishers_exact, fishers_exact_with_odds_ratio};
use statrs_fix::stats_tests::ks_test::{
    KSOneSampleAlternativeMethod as One, KSTwoSampleAlternativeMethod as Two, ks_onesample,
    ks_twosample,
};
use statrs_fix::stats_tests::skewtest::skewtest;

use crate::watchdog::Watchdog;

/// Within `tolerance` of `want`, relative to it; infinities, zeros and their signs exactly.
#[track_caller]
fn assert_near(got: f64, want: f64, tolerance: f64, what: &str) {
    let near = if want == 0.0 || want.is_infinite() {
        got.to_bits() == want.to_bits()
    } else {
        // Subnormal numbers keep the spacing of the smallest normal ones.
        (got - want).abs() <= tolerance * want.abs().max(f64::MIN_POSITIVE)
    };
    assert!(near, "{what}: {got:e}, want {want:e}");
}

/// `x` and `Gamma(x)`: both sides of every change of method, the last finite values, values next
/// to a pole, subnormal ones and ones that underflow, with their signs.
#[rustfmt::skip]
const GAMMA: &[(f64, f64)] = &[
    (1e-300, 9.999999999999999e299),
    (-1e-300, -9.999999999999999e299),
    (1e-5, 99999.42279422555),
    (0.3, 2.991568987687591),
    (-0.3, -4.326851108825193),
    (-0.49, -3.547785854007886),
    (0.49, 1.8080512889238929),
    (0.5, 1.772453850905516),
    (0.51, 1.738415068463864),
    (0.99, 1.0058719796441078),
    (1.01, 0.9943258511915061),
    (1.49, 0.8859451315727075),
    (1.5, 0.886226925452758),
    (1.51, 0.8865916849165707),
    (2.49, 1.3200582460433343),
    (2.5, 1.329340388179137),
    (2.51, 1.3387534442240214),
    (3.5, 3.3233509704478426),
    (5.5, 52.34277778455352),
    (7.0, 720.0),
    (9.99, 354802.0170198311),
    (10.0, 362880.0),
    (10.01, 371145.8022810714),
    (60.3, 4.728333728886233e80),
    (140.7, 3.054541379324594e240),
    (171.0, 7.257415615307999e306),
    (171.6, 1.5858969096672565e308),
    (171.6243769563027, 1.7976931348622299e308),
    (-0.51, -3.545198605733123),
    (-0.9999, -10000.422925525278),
    (-1.5, 2.363271801207355),
    (-2.0000001, -4999999.546790821),
    (-7.5, 0.00022384932885968948),
    (-9.99, 2.821758699222397e-5),
    (-10.01, -2.6921100571835557e-5),
    (-10.5, -2.640121820547716e-7),
    (-37.25, 1.3033344495612667e-43),
    (-99.999, 1.0764632935700537e-155),
    (-140.3, -6.540938544673068e-242),
    (-168.5, -9.573734398758536e-304),
    (-170.5, -3.3127395215386074e-308),
    (-176.0000001, -5.052975367e-314),
    (-183.5, 0.0),
    (-184.5, -0.0),
    (-184.00000000000003, -0.0),
    (-201.5, 0.0),
];

/// `x` and `ln Gamma(x)`, as above.
#[rustfmt::skip]
const LN_GAMMA: &[(f64, f64)] = &[
    (1e-310, 713.8013788281542),
    (1e-300, 690.7755278982137),
    (1e-5, 11.512919692895826),
    (0.3, 1.0957979948180756),
    (0.49, 0.592249629335267),
    (0.5, 0.5723649429247001),
    (0.7, 0.26086724653166654),
    (0.999, 0.0005780385328913802),
    (1.001, -0.0005763935982833062),
    (1.49, -0.12110025854219772),
    (1.5, -0.12078223763524522),
    (1.51, -0.12037073533396486),
    (1.999, -0.0004224618006921073),
    (2.001, 0.000423106734800117),
    (2.49, 0.2776758614151702),
    (2.51, 0.29173891549286796),
    (5.5, 3.9578139676187165),
    (9.99, 12.779315214350193),
    (10.0, 12.801827480081469),
    (10.01, 12.824350262448247),
    (15.0, 25.19122118273868),
    (171.6, 709.6573587630563),
    (1000.0, 5905.220423209181),
    (10000000000.0, 220258509288.81058),
    (1e306, f64::INFINITY),
    (-1.5, 0.860047015376481),
    (-3.3, -0.8243558050174264),
    (-9.7, -13.046545354948776),
    (-11.9999, -10.77662150813249),
    (-11.4, -17.29133385739704),
    (-149.5, -601.369224984736),
    (-149.99, -600.3646318476107),
    (-151.5, -611.4037736938743),
    (-151.0001, -600.8275473566233),
    (-153.5, -621.4646388569491),
    (-199.7, -860.28530191655),
    (-1235.25, -7561.517366304532),
];

/// `x`, `ln cdf(x)` and `ln sf(x)` of the normal distribution with mean 1.5 and standard deviation
/// 2.5, up to 1e160 standard deviations out and on both sides of the 30 where the method changes.
#[rustfmt::skip]
const NORMAL_LOGS: &[(f64, f64, f64)] = &[
    (-2.5e160, f64::NEG_INFINITY, 0.0),
    (-249998.5, -5000000012.431864, -0.0),
    (-148.5, -1805.0135606805673, -0.0),
    (-78.5, -516.3856486257254, -5.452080603512396e-225),
    (-74.0, -460.34787391138576, -1.1842914786109125e-200),
    (-73.5, -454.3212439563432, -4.906713927148187e-198),
    (-73.0, -448.334569849474, -1.953305927173015e-195),
    (-28.5, -75.4106730015688, -1.776482112077679e-33),
    (-3.5, -3.783184333682032, -0.02301290932896349),
    (0.5, -1.0654340491895766, -0.42247637022777607),
    (1.5, -LN_2, -LN_2),
    (2.5, -0.42247637022777607, -1.0654340491895766),
    (6.5, -0.02301290932896349, -3.783184333682032),
    (31.5, -1.776482112077679e-33, -75.4106730015688),
    (94.0, -5.725571222524577e-300, -689.0305855768906),
    (151.5, -0.0, -1805.0135606805673),
];

#[test]
fn gamma_and_its_logarithm() {
    let dog = Watchdog::start("gamma_and_its_logarithm");
    for &(x, want) in GAMMA {
        assert_near(dog.time(|| gamma(x)), want, 1.5e-15, &format!("gamma({x})"));
    }
    for &(x, want) in LN_GAMMA {
        let got = dog.time(|| ln_gamma(x));
        // Next to a zero left of 0 the logarithm of a value near 1 is taken.
        let tolerance = if x < 0.0 { 4e-15 } else { 7e-16 };
        assert_near(got, want, tolerance, &format!("ln_gamma({x})"));
    }
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    for (x, value, logarithm) in [
        (0.0, inf, inf),
        (-0.0, -inf, inf),
        (171.624_376_956_302_75, inf, 709.782_712_893_384_1),
        (172.5, inf, 714.287_746_297_534_2),
        (1e300, inf, 6.897_755_278_982_137e302),
        (inf, inf, inf),
    ] {
        assert_near(gamma(x), value, 0.0, "gamma at an end");
        assert_near(ln_gamma(x), logarithm, 3e-16, "ln_gamma at an end");
    }
    for x in [-1.0, -2.0, -10.0, -151.0, -1e300, -inf, nan] {
        assert!(gamma(x).is_nan(), "gamma({x})");
        assert_eq!(ln_gamma(x) == inf, !x.is_nan(), "ln_gamma({x})");
    }
    // The gamma function is negative there.
    for x in [-1e-310, -0.5, -2.5, -10.5, -150.5, -152.5, -1234.75] {
        assert!(ln_gamma(x).is_nan(), "ln_gamma({x})");
    }
}

#[test]
fn logarithms_of_the_tails() {
    let normal = Normal::new(1.5, 2.5).expect("valid parameters");
    for &(x, ln_cdf, ln_sf) in NORMAL_LOGS {
        // -0 and 0 are the same logarithm. A tiny one is a probability, which the rounding
        // error of x / 2.5 moves by z^2 times as much.
        for (got, want) in [(normal.ln_cdf(x), ln_cdf), (normal.ln_sf(x), ln_sf)] {
            let tolerance = if want.abs() < 1e-30 { 2e-13 } else { 4e-15 };
            assert_near(got + 0.0, want + 0.0, tolerance, "a normal logarithm");
        }
    }
    let exp = Exp::new(0.5).expect("valid parameters");
    // The default takes the smaller of the two probabilities: ln(1 - e^-50) is -e^-50.
    assert_near(
        exp.ln_cdf(100.0),
        -1.928_749_847_963_917_8e-22,
        3e-16,
        "Exp ln_cdf",
    );
    assert_near(
        exp.ln_cdf(1e-300),
        -691.468_675_078_773_7,
        3e-16,
        "Exp ln_cdf",
    );
    assert_near(exp.ln_sf(1e10), -5e9, 0.0, "Exp ln_sf");
    assert_eq!(exp.ln_sf(-1.0), 0.0);
    assert_near(exp.ln_sf(0.5), -0.25, 0.0, "Exp ln_sf");
    let uniform = Uniform::new(0.0, 1.0).expect("valid parameters");
    assert_near(uniform.ln_sf(1e-20), -1e-20, 3e-16, "Uniform ln_sf");
    assert_near(
        uniform.ln_cdf(1e-20),
        -46.051_701_859_880_914,
        3e-16,
        "Uniform ln_cdf",
    );
    assert_near(uniform.ln_cdf(0.5), -LN_2, 0.0, "Uniform ln_cdf");
    // One value whose tail the survival function cannot hold: A^2 is z^2/2 + ... - 1.
    let (statistic, _) = anderson_darling(&[151.5], &normal).expect("a sample");
    assert_near(
        statistic,
        1_805.013_560_680_567_3 - 1.0,
        1e-15,
        "anderson_darling",
    );
    let (statistic, _) = anderson_darling(&[2.0], &uniform).expect("a sample");
    assert_eq!(statistic, f64::INFINITY);
}

/// A row of [`KS_ONE`].
type OneSample = (u32, f64, f64, f64, f64, f64, f64, f64, f64);

/// The one-sample test of the `n` values `(i + 1/2) (1 - shift) / n` against the uniform
/// distribution: `n`, `shift`, the statistic and p-value for `Less` and for `Greater`, then the
/// two-sided p-values, exact, asymptotic and approximate.
#[rustfmt::skip]
const KS_ONE: &[OneSample] = &[
    (1, 0.0, 0.5, 0.5, 0.5, 0.5, 1.0, 0.9639452436648751, 1.0),
    (1, 0.25, 0.375, 0.625, 0.625, 0.375, 0.75, 0.8295530621901475, 0.75),
    (2, 0.1, 0.225, 0.724375, 0.32499999999999996, 0.5693750000000001, 0.9550000000000001, 0.9841360741934249, 1.0),
    (3, 0.2, 0.13333333333333333, 0.8287407407407408, 0.33333333333333337, 0.40740740740740733, 0.7777777777777777, 0.8927783372501085, 0.8148148148148147),
    (4, 0.3, 0.0875, 0.8874628662109375, 0.38750000000000007, 0.2406914794921874, 0.4778589843749998, 0.5852988402834383, 0.4813829589843748),
    (5, 0.05, 0.095, 0.863422209690625, 0.14500000000000013, 0.7507759501593747, 0.9992914119999999, 0.9999381202166138, 1.0),
    (10, 0.0, 0.050000000000000044, 0.9224335892010741, 0.050000000000000044, 0.9224335892010741, 1.0, 1.0, 1.0),
    (10, 0.2, 0.04, 0.9430675275031406, 0.24, 0.2722925418645272, 0.5354975540922942, 0.6121275980295744, 0.5445850837290545),
    (10, 0.4, 0.03, 0.9608568044851227, 0.42999999999999994, 0.016973348212865755, 0.0339466928190929, 0.04954529274470429, 0.03394669642573151),
    (10, 0.7, 0.015000000000000003, 0.9828491503690865, 0.715, 5.430598693409774e-6, 1.0861197386819547e-5, 7.254142213665968e-5, 1.0861197386819547e-5),
    (17, 0.21, 0.02323529411764706, 0.966445068116657, 0.2332352941176471, 0.1346983867828563, 0.2689064567290541, 0.31338946601584816, 0.2693967735657126),
    (30, 0.1, 0.015000000000000001, 0.9769002923080169, 0.11499999999999999, 0.42036855820079183, 0.7805978515427905, 0.8224233977892386, 0.8407371164015837),
    (40, 0.45, 0.006875000000000001, 0.9910191083831426, 0.4568749999999999, 1.8726338604217827e-8, 3.7452677208435655e-8, 1.1190292646815783e-7, 3.7452677208435655e-8),
    (40, 0.55, 0.005625, 0.9929995022063434, 0.555625, 1.8971871871726375e-12, 3.794374374345275e-12, 3.758620318498069e-11, 3.794374374345275e-12),
    (100, 0.05, 0.00475, 0.9924065859561981, 0.054750000000000076, 0.5298999718111381, 0.9091217986770261, 0.9253054244494823, 1.0),
    (100, 0.12, 0.0044, 0.993204578865812, 0.12439999999999996, 0.0414980987879412, 0.0829909645800284, 0.09053510439545888, 0.0829961975758824),
    (169, 0.0, 0.0029585798816568545, 0.995140104273315, 0.0029585798816568597, 0.9951401042733149, 1.0, 1.0, 1.0),
    (169, 0.06, 0.0027810650887573965, 0.9955655462792762, 0.06278106508875747, 0.2532182015739157, 0.49832316605388355, 0.5180977964842356, 0.5064364031478314),
    (169, 0.3, 0.0020710059171597634, 0.99706823787883, 0.30207100591715985, 1.772860945596743e-14, 3.545721891193486e-14, 8.06786412184543e-14, 3.545721891193486e-14),
];

#[test]
fn one_sample_distances() {
    let dog = Watchdog::start("one_sample_distances");
    let uniform = Uniform::new(0.0, 1.0).expect("valid parameters");
    for &(n, shift, less, p_less, greater, p_greater, exact, asymptotic, approximate) in KS_ONE {
        let sample: Vec<f64> = (0..n)
            .map(|i| (f64::from(i) + 0.5) * (1.0 - shift) / f64::from(n))
            .collect();
        let both = less.max(greater);
        for (method, distance, pvalue) in [
            (One::Less, less, p_less),
            (One::Greater, greater, p_greater),
            (One::TwoSidedExact, both, exact),
            (One::TwoSidedAsymptotic, both, asymptotic),
            (One::TwoSidedApproximate, both, approximate),
        ] {
            let what = format!("{n} values, shift {shift}");
            let (d, p) = dog
                .time(|| ks_onesample(sample.clone(), &uniform, method, NaNPolicy::Error))
                .expect("a sample");
            // The distance is a difference of numbers up to 1.
            assert!(
                (d - distance).abs() <= 3e-16,
                "{what}: {d}, want {distance}"
            );
            // d (1 +- 1e-16 / d) moves the p-value by up to 4 n d times 1e-16.
            assert_near(p, pvalue, 2e-13, &what);
        }
    }
    // Both series of the limit distribution hold where d^2 n = 1.
    let sample = vec![0.5, 0.625, 0.75, 0.875];
    let (d, p) = ks_onesample(sample, &uniform, One::TwoSidedAsymptotic, NaNPolicy::Error)
        .expect("a sample");
    assert_eq!(d, 0.5);
    assert_near(p, 0.269_999_671_677_354_56, 1e-15, "d^2 n = 1");
    // The largest sample of the exact method and its other errors.
    let sample = |n: u32| -> Vec<f64> { (0..n).map(|i| f64::from(i) / 200.0).collect() };
    let run = |x: Vec<f64>, method| ks_onesample(x, &uniform, method, NaNPolicy::Error);
    assert!(run(sample(169), One::TwoSidedExact).is_ok());
    let error = run(sample(170), One::TwoSidedExact).err();
    assert_eq!(error, Some(KSTestError::ExactAndTooLarge));
    let error = run(vec![0.5, 0.25, 0.5], One::TwoSidedExact).err();
    assert_eq!(error, Some(KSTestError::ExactAndTies));
    assert!(run(vec![0.5, 0.25, 0.5], One::Less).is_ok());
    assert_eq!(
        run(vec![], One::Less).err(),
        Some(KSTestError::SampleTooSmall)
    );
    let with_nan = || vec![0.75, f64::NAN, 0.25];
    let error = run(with_nan(), One::Greater).err();
    assert_eq!(error, Some(KSTestError::SampleContainsNaN));
    let policy = |policy| ks_onesample(with_nan(), &uniform, One::Greater, policy);
    let (d, p) = policy(NaNPolicy::Propogate).expect("NaN");
    assert!(d.is_nan() && p.is_nan());
    // (1 - d)^2 + 2 d (1/2 - d) with d = 1/4.
    assert_eq!(policy(NaNPolicy::Emit), Ok((0.25, 0.6875)));
}

#[test]
fn two_sample_distances() {
    let run = |x: &[f64], y: &[f64], method| {
        ks_twosample(x.to_vec(), y.to_vec(), method, NaNPolicy::Error)
    };
    let (x, y) = ([1.0, 2.0, 3.0], [2.5, 3.5, 4.5, 5.5]);
    // 8 of the 35 orders of 3 and 4 values are 3/4 or more apart; x runs ahead of y only.
    let (d, p) = run(&x, &y, Two::TwoSidedExact).expect("samples");
    assert_eq!(d, 0.75);
    assert_near(p, 8.0 / 35.0, 2e-16, "exact p-value");
    assert_eq!(run(&y, &x, Two::TwoSidedExact), Ok((d, p)));
    assert_eq!(run(&x, &y, Two::LessAsymptotic), Ok((0.0, 1.0)));
    assert_eq!(run(&y, &x, Two::GreaterAsymptotic), Ok((0.0, 1.0)));
    let one_sided = run(&x, &y, Two::GreaterAsymptotic).expect("samples");
    assert_eq!(run(&y, &x, Two::LessAsymptotic), Ok(one_sided));
    assert_eq!(one_sided.0, 0.75);
    // One value each: the two orders are equally far apart.
    assert_eq!(run(&[1.0], &[2.0], Two::TwoSidedExact), Ok((1.0, 1.0)));
    // Equal samples meet everywhere, ties included.
    let ties = [0.1, 0.1, 0.2, 0.3, 0.3, 0.3];
    assert_eq!(run(&ties, &ties, Two::TwoSidedExact), Ok((0.0, 1.0)));
    let twice: Vec<f64> = ties.iter().chain(&ties).copied().collect();
    assert_eq!(run(&ties, &twice, Two::TwoSidedAsymptotic), Ok((0.0, 1.0)));

    let long: Vec<f64> = (0..101).map(f64::from).collect();
    assert!(run(&long[..100], &long[..100], Two::TwoSidedExact).is_ok());
    let error = run(&long, &long[..100], Two::TwoSidedExact).err();
    assert_eq!(error, Some(KSTestError::ExactAndTooLarge));
    for (x, y) in [(&[][..], &x[..]), (&x[..], &[][..])] {
        let error = run(x, y, Two::LessAsymptotic).err();
        assert_eq!(error, Some(KSTestError::SampleTooSmall));
    }
    let with_nan = [1.0, 2.0, f64::NAN, 3.0];
    for (first, second) in [(&with_nan[..], &y[..]), (&y[..], &with_nan[..])] {
        let policy =
            |policy| ks_twosample(first.to_vec(), second.to_vec(), Two::TwoSidedExact, policy);
        let error = policy(NaNPolicy::Error).err();
        assert_eq!(error, Some(KSTestError::SampleContainsNaN));
        let (d, p_nan) = policy(NaNPolicy::Propogate).expect("NaN");
        assert!(d.is_nan() && p_nan.is_nan());
        assert_eq!(policy(NaNPolicy::Emit), Ok((0.75, p)));
    }
}

/// Tables with the p-values for `Less`, `Greater` and `TwoSided`: the observed count below, at and
/// above the mode, at each end of its range, with an equally probable count on the other side and
/// with one end of the range that is too probable to count.
#[rustfmt::skip]
const FISHER: &[([u64; 4], f64, f64, f64)] = &[
    ([3, 2, 1, 4], 0.9761904761904762, 0.2619047619047619, 0.5238095238095238),
    ([1, 4, 3, 2], 0.2619047619047619, 0.9761904761904762, 0.5238095238095238),
    ([0, 5, 5, 0], 0.003968253968253968, 1.0, 0.007936507936507936),
    ([5, 0, 0, 5], 1.0, 0.003968253968253968, 0.007936507936507936),
    ([2, 3, 3, 2], 0.5, 0.8968253968253969, 1.0),
    ([8, 2, 1, 5], 0.9991258741258742, 0.024475524475524476, 0.03496503496503497),
    ([0, 3, 7, 1], 0.024242424242424242, 1.0, 0.024242424242424242),
    ([1, 9, 11, 3], 0.0013797280926100418, 0.9999663480953022, 0.0027594561852200836),
    ([4, 0, 3, 9], 1.0, 0.019230769230769232, 0.019230769230769232),
    ([2, 1, 30, 40], 0.9202521062447746, 0.40671425815164963, 0.5781079169078397),
    ([0, 2, 30, 40], 0.3368544600938967, 1.0, 0.5070422535211268),
    ([3, 0, 30, 40], 1.0, 0.08772268313074796, 0.08772268313074796),
    ([150, 20, 100, 60], 0.9999999929889619, 3.298140683521595e-08, 4.340582774545349e-08),
    ([20, 150, 60, 100], 3.298140683521595e-08, 0.9999999929889619, 4.340582774545349e-08),
    ([40, 60, 55, 45], 0.02358274269150964, 0.9883816500328609, 0.04716548538301928),
    ([500, 500, 480, 520], 0.8262197610677726, 0.1976998390470136, 0.3953996780940272),
    ([7, 17, 15, 5], 0.002884193375234975, 0.9996660651955468, 0.00576838675046995),
    ([1000, 2000, 1500, 2500], 0.00017180089568652736, 0.9998585956558841, 0.00034420275322334014),
];

#[test]
fn fisher_tables() {
    let dog = Watchdog::start("fisher_tables");
    for &(table, less, greater, two_sided) in FISHER {
        for (alternative, want) in [
            (Alternative::Less, less),
            (Alternative::Greater, greater),
            (Alternative::TwoSided, two_sided),
        ] {
            let got = dog
                .time(|| fishers_exact(&table, alternative))
                .expect("a table");
            assert_near(got, want, 3e-14, &format!("{table:?}"));
        }
    }
    // The products of the odds ratio need more than 64 bits.
    let big = 1 << 40;
    let (odds, p) = fishers_exact_with_odds_ratio(&[big, big, big, big], Alternative::TwoSided)
        .expect("a table");
    assert_eq!((odds, p), (1.0, 1.0));
    let run = |table: [u64; 4]| fishers_exact_with_odds_ratio(&table, Alternative::Less);
    assert_eq!(run([3, 0, 2, 4]).map(|r| r.0), Ok(f64::INFINITY));
    assert_eq!(run([3, 2, 0, 4]).map(|r| r.0), Ok(f64::INFINITY));
    assert_eq!(run([3, 2, 1, 4]).map(|r| r.0), Ok(6.0));
    for empty in [[0, 1, 0, 2], [1, 0, 2, 0], [0, 0, 1, 2], [1, 2, 0, 0]] {
        let (odds, p) = run(empty).expect("an empty row or column");
        assert!(odds.is_nan() && p == 1.0);
        assert_eq!(fishers_exact(&empty, Alternative::TwoSided), Ok(1.0));
    }
    // Not even where the counts add up to more than 2^64.
    let max = u64::MAX;
    for empty in [
        [0, max, 0, max],
        [max, 0, max, 0],
        [0, 0, max, max],
        [max, max, 0, 0],
    ] {
        assert_eq!(fishers_exact(&empty, Alternative::Less), Ok(1.0));
    }
    // The four counts add up to 2^64.
    let error = Err(FishersExactTestError::from(
        HypergeometricError::TooManySuccesses,
    ));
    assert_eq!(
        fishers_exact(&[u64::MAX - 2, 1, 1, 1], Alternative::Less),
        error
    );
}

#[test]
fn analysis_of_variance() {
    let nan = f64::NAN;
    let groups = || {
        vec![
            vec![1.0, 2.0, 4.0],
            vec![3.0, 8.0, 5.0, 9.0],
            vec![6.0, 0.5],
        ]
    };
    let near = |(f, p): (f64, f64)| {
        assert_near(f, 2.046_033_300_685_602, 1e-15, "F");
        assert_near(p, 0.210_142_273_909_349_86, 1e-14, "p-value");
    };
    near(f_oneway(groups(), NaNPolicy::Error).expect("groups"));
    // The place and the unit do not matter.
    for (unit, shift) in [
        (1.0, 1024.0),
        // The last bit of these values is 1/2.
        (1.0, 2f64.powi(51)),
        (2f64.powi(900), 0.0),
        (2f64.powi(-1000), 0.0),
    ] {
        let moved = groups()
            .into_iter()
            .map(|v| v.into_iter().map(|x| (x + shift) * unit).collect())
            .collect();
        near(f_oneway(moved, NaNPolicy::Error).expect("groups"));
    }
    let with_nan = || {
        let mut groups = groups();
        groups[1].insert(2, nan);
        groups
    };
    near(f_oneway(with_nan(), NaNPolicy::Emit).expect("groups"));
    let (f, p) = f_oneway(with_nan(), NaNPolicy::Propogate).expect("NaN");
    assert!(f.is_nan() && p.is_nan());
    let error = f_oneway(with_nan(), NaNPolicy::Error);
    assert_eq!(error, Err(FOneWayTestError::SampleContainsNaN));
    // Those that statrs rejects, and one that it does not.
    for samples in [
        vec![],
        vec![vec![1.0, 2.0]],
        vec![vec![1.0, 2.0], vec![]],
        vec![vec![1.0], vec![2.0]],
        vec![vec![1.0, 2.0], vec![nan]],
        vec![vec![1.0, 2.0], vec![3.0, 3.0]],
    ] {
        let up = up_f_oneway(samples.clone(), NaNPolicy::Emit);
        assert!(up.is_err());
        assert_eq!(f_oneway(samples, NaNPolicy::Emit), up);
    }
    assert!(f_oneway(vec![vec![1.0, 2.0], vec![3.0]], NaNPolicy::Error).is_ok());
}

#[test]
fn skewness_test() {
    let sample = [1.0, 2.0, 4.0, 3.0, 8.0, 5.0, 9.0, 6.0, 0.5];
    let mut with_nan = sample.to_vec();
    with_nan.insert(1, f64::NAN);
    for (alternative, p) in [
        (Alternative::Less, 0.694_836_306_318_148_6),
        (Alternative::Greater, 0.305_163_693_681_851_4),
        (Alternative::TwoSided, 0.610_327_387_363_702_8),
    ] {
        let got = skewtest(with_nan.clone(), alternative, NaNPolicy::Emit).expect("a sample");
        assert_near(got.0, 0.509_606_188_603_540_5, 2e-15, "z");
        assert_near(got.1, p, 2e-15, "p-value");
    }
    // A symmetric sample.
    let symmetric = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0].to_vec();
    let got = skewtest(symmetric, Alternative::TwoSided, NaNPolicy::Error);
    assert_eq!(got, Ok((0.0, 1.0)));
}

#[test]
fn densities_of_neighbours() {
    // Four places at the distances 0, 1, 2 and 5 from the origin.
    let line = vec![[0.0], [1.0], [-2.0], [5.0]];
    let plane = vec![[0.0, 0.0], [0.0, 1.0], [-2.0, 0.0], [3.0, 4.0]];
    let space = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-2.0, 0.0, 0.0],
        [3.0, 0.0, 4.0],
    ];
    // The neighbours within h, over the volume of the ball out to the last of them.
    for (h, k, r) in [
        (1.5, 2.0, 1.0f64),
        (2.0, 3.0, 2.0),
        (4.9, 3.0, 2.0),
        (6.0, 4.0, 5.0),
    ] {
        let volumes = [2.0 * r, PI * r * r, 4.0 / 3.0 * PI * r.powi(3)];
        let densities = [
            knn_pdf(&[0.0], &line, Some(h)),
            knn_pdf(&[0.0, 0.0], &plane, Some(h)),
            knn_pdf(&[0.0, 0.0, 0.0], &space, Some(h)),
        ];
        for (density, volume) in densities.into_iter().zip(volumes) {
            assert_near(
                density.expect("neighbours"),
                k / 4.0 / volume,
                1e-15,
                "knn_pdf",
            );
        }
        // The kernel density with that distance as its bandwidth.
        let kernel =
            |d: f64, power| (-0.5 * (d / r).powi(2)).exp() / (r * (2.0 * PI).sqrt()).powi(power);
        let sum = |power| {
            [0.0, 1.0, 2.0, 5.0]
                .map(|d| kernel(d, power))
                .iter()
                .sum::<f64>()
                / 4.0
        };
        let density = kde_pdf(&[0.0], &line, Some(h)).expect("neighbours");
        assert_near(density, sum(1), 1e-15, "kde_pdf");
        let density = kde_pdf(&[0.0, 0.0], &plane, Some(h)).expect("neighbours");
        assert_near(density, sum(2), 1e-15, "kde_pdf");
        let density = kde_pdf(&[0.0, 0.0, 0.0], &space, Some(h)).expect("neighbours");
        assert_near(density, sum(3), 1e-15, "kde_pdf");
    }
    // Without a bandwidth: the 0.587 n^(4/5) nearest, which are 2 of 4 and 1 of 1.
    let density = knn_pdf(&[0.0], &line, None).expect("neighbours");
    assert_near(density, 2.0 / 4.0 / 2.0, 1e-15, "knn_pdf");
    let density = knn_pdf(&[3.0], &vec![[1.0]], None).expect("neighbours");
    assert_near(density, 1.0 / 4.0, 1e-15, "knn_pdf");

    let none = |h| {
        [
            kde_pdf(&[10.0], &line, Some(h)).err(),
            knn_pdf(&[10.0], &line, Some(h)).err(),
        ]
    };
    for h in [4.9, 0.0, -100.0] {
        for error in none(h) {
            assert!(
                matches!(error, Some(DensityError::EmptyNeighborhood)),
                "{h}"
            );
        }
    }
    let empty: Vec<[f64; 1]> = vec![];
    for error in [
        kde_pdf(&[0.0], &empty, None).err(),
        knn_pdf(&[0.0], &empty, None).err(),
    ] {
        assert!(matches!(error, Some(DensityError::EmptySample)));
    }
}
