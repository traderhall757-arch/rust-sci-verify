//! The hypothesis tests of `scirs2_stats_fix` where the datasets do not go: what is refused, NaN and its
//! policies, the ends of the number range, single precision, and what the results hold beside the
//! statistic and the p-value. Reference values: mpmath with 50 digits, by the datasets' functions.

#![expect(clippy::float_cmp, reason = "exact results are meant")]

use scirs2_core::ndarray::{Array1, Array2, array};
use scirs2_stats as release;
use scirs2_stats::error::StatsResult;
use scirs2_stats::nonparametric::NonparametricTestResult;
use scirs2_stats::tests::chi2_test::ChiSquareResult;
use scirs2_stats::tests::ttest::{Alternative, TTestResult};
use scirs2_stats_fix::contingency::chi2_contingency;
use scirs2_stats_fix::distributions::chi_square::ChiSquare;
use scirs2_stats_fix::nonparametric::{mann_whitney_u, wilcoxon_signed_rank};
use scirs2_stats_fix::tests;
use scirs2_stats_fix::tests::anova::{one_way_anova, tukey_hsd};
use scirs2_stats_fix::tests::chi2_test::{chi2_gof, chi2_independence, chi2_yates};
use scirs2_stats_fix::tests::nonparametric::{mann_whitney, wilcoxon};
use scirs2_stats_fix::tests::ttest::{ttest_1samp, ttest_ind, ttest_ind_from_stats, ttest_rel};

fn assert_close(got: f64, want: f64) {
    assert!((got - want).abs() <= 3e-14 * want.abs(), "{got:e} {want:e}");
}

fn assert_t(result: StatsResult<TTestResult<f64>>, want: [f64; 3]) {
    let result = result.expect("a result");
    let got = [result.statistic, result.df, result.pvalue];
    for (got, want) in got.into_iter().zip(want) {
        assert_close(got, want);
    }
}
/// `1 - cdf` gave 0 for the larger of the samples and 4e-23 for the smaller one.
#[test]
fn small_p_values_on_both_sides() {
    let x = Array1::from_iter((0..30).map(|i| (i % 10) as f64));
    let y = &x + 12.0;
    for (a, b, alternative, sign, p) in [
        (&y, &x, Alternative::TwoSided, 1.0, 8.075981565635235e-23),
        (&y, &x, Alternative::Greater, 1.0, 4.0379907828176173e-23),
        (&x, &y, Alternative::Less, -1.0, 4.0379907828176173e-23),
    ] {
        let result = ttest_ind(&a.view(), &b.view(), true, alternative, "propagate");
        assert_t(result, [sign * 15.908831166710806, 58.0, p]);
    }
    let result = ttest_ind(
        &x.view(),
        &y.view(),
        true,
        Alternative::Greater,
        "propagate",
    );
    assert_eq!(result.expect("a result").pvalue, 1.0);
}
/// The statistic does not depend on the unit, and the squares of the values and of their
/// variances must not overflow or underflow.
#[test]
fn values_of_every_size() {
    let (x, y) = (
        array![1.0, 2.0, 3.0, 4.0, 5.0],
        array![4.0, 6.0, 5.0, 8.0, 7.0],
    );
    let p = 0.01707168123378265;
    for unit in [-1000, -530, -265, 0, 260, 520, 1020].map(|e| 2f64.powi(e)) {
        let (x, y) = (&x * unit, &y * unit);
        for equal_var in [true, false] {
            let result = ttest_ind(
                &x.view(),
                &y.view(),
                equal_var,
                Alternative::TwoSided,
                "raise",
            );
            assert_t(result, [-3.0, 8.0, p]);
        }
        let zeros = Array1::zeros(5);
        // The mean 3 over sqrt(2.5 / 5)
        let result = ttest_rel(&x.view(), &zeros.view(), Alternative::TwoSided, "raise");
        let result = result.expect("a result");
        assert_close(result.statistic, 18f64.sqrt());
        let single = ttest_1samp(&x.view(), 0.0, Alternative::TwoSided, "raise");
        assert_eq!(single.expect("a result").pvalue, result.pvalue);
    }
    let (x, y) = (
        array![1e200, 3e200, 4e200],
        array![1e-200, 2e-200, 5e-200, 3e-200],
    );
    let result = ttest_ind(&x.view(), &y.view(), false, Alternative::TwoSided, "raise");
    assert_t(result, [3.023715784073818, 2.0, 0.0941783726843234]);
    let result = ttest_ind_from_stats(
        5.48e200,
        0.49e200,
        5,
        4.94e200,
        0.21e200,
        5,
        false,
        Alternative::TwoSided,
    );
    assert_t(
        result,
        [2.2649922752709974, 5.42143432715552, 0.06878377510413168],
    );
}
/// Data far from 0 compared with their spread: the difference of two rounded means has no
/// digits left.
#[test]
fn values_far_from_zero() {
    let x = array![0.125, 0.5, 0.25, 0.875, 0.375];
    let y = array![0.625, 1.0, 0.875, 0.75, 1.25, 1.375, 0.5];
    for offset in [0.0, 1e8, 1e12] {
        let (x, y) = (&x + offset, &y + offset);
        let result = ttest_ind(&x.view(), &y.view(), false, Alternative::TwoSided, "raise");
        assert_t(
            result,
            [-2.7484564142101187, 9.339083764254877, 0.02179994464395909],
        );
    }
    // One pair that is much larger than the differences
    let (x, y) = (array![1e16, 3.0, 5.0, 8.0], array![1e16, 1.0, 2.0, 9.0]);
    let result = ttest_rel(&x.view(), &y.view(), Alternative::TwoSided, "raise");
    assert_t(result, [1.0954451150103321, 3.0, 0.353387466288698]);
    // Differences that are no doubles, in units from 1e-181 to 1e181
    let (x, y) = (Array1::from_elem(4, 1e16), array![0.3, 0.7, 0.1, 0.6]);
    for unit in [-600, 0, 600].map(|e| 2f64.powi(e)) {
        let (x, y) = (&x * unit, &y * unit);
        let result = ttest_rel(&x.view(), &y.view(), Alternative::TwoSided, "raise");
        assert_close(result.expect("a result").statistic, 7.262730392025629e+16);
    }
}
#[test]
fn constant_samples() {
    let (x, y) = (Array1::from_elem(3, 0.1f64), Array1::from_elem(4, 0.1f64));
    for equal_var in [true, false] {
        // 0 / 0: the rounded means of the two samples differ, the samples do not.
        let result = ttest_ind(
            &x.view(),
            &y.view(),
            equal_var,
            Alternative::TwoSided,
            "raise",
        )
        .expect("a result");
        assert!(result.statistic.is_nan() && result.pvalue.is_nan());
        let result = ttest_ind(
            &x.view(),
            &(&y * 2.0).view(),
            equal_var,
            Alternative::Less,
            "raise",
        )
        .expect("a result");
        assert_eq!((result.statistic, result.pvalue), (f64::NEG_INFINITY, 0.0));
    }
    let result = ttest_1samp(&x.view(), 0.1, Alternative::TwoSided, "raise").expect("a result");
    assert!(result.statistic.is_nan() && result.pvalue.is_nan());
    let one = array![1.0];
    assert!(ttest_1samp(&one.view(), 0.0, Alternative::TwoSided, "raise").is_err());
    assert!(
        ttest_ind(
            &one.view(),
            &x.view(),
            false,
            Alternative::TwoSided,
            "raise"
        )
        .is_err()
    );
    assert!(
        ttest_ind(
            &one.view(),
            &one.view(),
            true,
            Alternative::TwoSided,
            "raise"
        )
        .is_err()
    );
}
/// Every policy for the pairs, and the mean difference in the description.
#[test]
fn ttest_rel_nan_policy_and_info() {
    let before = array![68.5, 70.2, f64::NAN, 65.3, 72.1, 69.8];
    let after = array![67.2, 68.5, 70.0, 66.1, 70.3, 68.7];
    let run = |policy| ttest_rel(&before.view(), &after.view(), Alternative::TwoSided, policy);
    let result = run("omit").expect("a result");
    assert_close(result.statistic, 2.1580355137078615);
    assert_close(result.pvalue, 0.09710264452263143);
    let info = result.info.expect("a description");
    assert!(
        info.contains("mean_diff=1.0199999999999") && info.ends_with("n_pairs=5"),
        "{info}"
    );
    let result = run("propagate").expect("a result");
    assert!(result.statistic.is_nan() && result.pvalue.is_nan());
    assert!(run("raise").is_err());
    assert!(run("other").is_err());
}
/// `tests::ttest_ind` and `tests::ttest_rel` ignored the alternative and the policy.
#[test]
fn the_functions_of_the_parent_module() {
    let before = array![68.5, 70.2, 65.3, 72.1, 69.8];
    let after = array![67.2, 68.5, 66.1, 70.3, 68.7];
    let (x, y) = (before.view(), after.view());
    for side in [
        Alternative::TwoSided,
        Alternative::Less,
        Alternative::Greater,
    ] {
        let paired = tests::ttest_rel(&x, &y, side, "raise").expect("a result");
        let want = ttest_rel(&x, &y, side, "raise").expect("a result");
        assert_eq!((paired.pvalue, paired.alternative), (want.pvalue, side));
        let two = tests::ttest_ind(&x, &y, false, side, "raise").expect("a result");
        let want = ttest_ind(&x, &y, false, side, "raise").expect("a result");
        assert_eq!((two.pvalue, two.alternative), (want.pvalue, side));
    }
    let less = tests::ttest_rel(&x, &y, Alternative::Less, "raise");
    assert_close(less.expect("a result").pvalue, 0.9514486777386842);
}
/// The continued fraction of the cdf started from the wrong value, and df within 0.001 of 2
/// took the formula for 2. Reference values: mpmath with 50 digits.
#[test]
fn chi_square_tails_match_reference_values() {
    for (df, x, cdf, sf) in [
        (3.0, 1.0, 0.1987480430987992, 0.8012519569012008),
        (3.0, 7.0, 0.9281022275035349, 0.07189777249646513),
        (2.0005, 3.0, 0.7767900149281436, 0.22320998507185635),
        (1e6, 1_001_000.0, 0.7603231951744787, 0.23967680482552137),
    ] {
        let dist = ChiSquare::new(df, 0.0, 1.0).expect("a distribution");
        for (got, want) in [(dist.cdf(x), cdf), (dist.sf(x), sf)] {
            let error: f64 = got / want - 1.0;
            assert!(error.abs() < 1e-14, "{df} {x}: {got} {want}");
        }
    }
    let dist = ChiSquare::new(3.0, 0.0, 1.0).expect("a distribution");
    let moved = ChiSquare::new(3.0, 1.0, 2.0).expect("a distribution");
    for x in [0.5, 3.0, 9.0] {
        let y = 1.0 + 2.0 * x;
        assert_eq!((moved.cdf(y), moved.sf(y)), (dist.cdf(x), dist.sf(x)));
    }
    let ends = [f64::NEG_INFINITY, -1.0, 0.0, f64::INFINITY];
    assert_eq!(ends.map(|x| dist.cdf(x)), [0.0, 0.0, 0.0, 1.0]);
    assert_eq!(ends.map(|x| dist.sf(x)), [1.0, 1.0, 1.0, 0.0]);
    assert!(dist.cdf(f64::NAN).is_nan() && dist.sf(f64::NAN).is_nan());
}
fn assert_chi2(result: StatsResult<ChiSquareResult<f64>>, want: (f64, f64)) {
    let result = result.expect("a result");
    assert_close(result.statistic, want.0);
    assert_close(result.p_value, want.1);
}
#[test]
fn small_p_values() {
    let table = array![[30, 2], [5, 40]];
    assert_chi2(
        chi2_independence(&table.view()),
        (51.511574074074076, 7.117624716207192e-13),
    );
    assert_chi2(
        chi2_yates(&table.view()),
        (48.232390046296295, 3.7858289379788936e-12),
    );
    let counts = array![10, 20, 30];
    let want = (10.0, 0.006737946999085467);
    assert_chi2(chi2_gof(&counts.view(), None), want);
    let uniform: StatsResult<ChiSquareResult<f64>> = chi2_gof(&counts.view(), None);
    assert_eq!(
        uniform.expect("a result").expected,
        array![[20.0], [20.0], [20.0]]
    );
    let expected = array![20.0, 20.0, 20.0];
    assert_chi2(chi2_gof(&counts.view(), Some(expected.view())), want);
}
/// Counts next to the expected ones, which a rounded expected value cannot tell apart.
#[test]
fn counts_close_to_the_expected_ones() {
    let table = array![[1_000_001, 2_000_000], [3_000_000, 6_000_000]];
    let result: StatsResult<ChiSquareResult<f64>> = chi2_independence(&table.view());
    let expected = result.as_ref().expect("a result").expected.clone();
    assert_close(expected[[1, 1]], 5_999_999.500_000_042);
    assert_chi2(result, (4.999997500001042e-07, 0.9994358106045154));
    let counts = array![1_000_000, 1_000_001, 1_000_003];
    assert_chi2(
        chi2_gof(&counts.view(), None),
        (4.666660444452741e-06, 0.9999976666725),
    );
}
#[test]
fn refused_tables() {
    for table in [array![[0, 0], [3, 4]], array![[3, 0], [4, 0]]] {
        assert!(chi2_independence::<f64, i32>(&table.view()).is_err());
        assert!(chi2_yates::<f64, i32>(&table.view()).is_err());
    }
    for counts in [array![5], array![0, 0]] {
        assert!(chi2_gof::<f64, i32>(&counts.view(), None).is_err());
    }
    let expected = array![5.0, 0.0];
    assert!(chi2_gof(&array![1, 2].view(), Some(expected.view())).is_err());
}
fn assert_table(table: Array2<f64>, correction: bool, lambda: Option<&str>, want: (f64, f64)) {
    let result = chi2_contingency(&table.view(), correction, lambda).expect("a result");
    for (got, want) in [(result.0, want.0), (result.1, want.1)] {
        assert!((got / want - 1.0).abs() < 2e-14, "{got:e} {want:e}");
    }
}
/// Reference values: mpmath with 50 digits, from the definitions.
#[test]
fn chi2_contingency_matches_reference_values() {
    let g = Some("log-likelihood");
    let table = array![[30.0, 2.0], [5.0, 40.0]];
    for (correction, lambda, want) in [
        (false, None, (51.511574074074076, 7.117624716207192e-13)),
        (true, None, (48.232390046296295, 3.7858289379788936e-12)),
        (false, g, (59.74986794231915, 1.0771239931590702e-14)),
        (true, g, (55.14116215894729, 1.1217692559877597e-13)),
    ] {
        assert_table(table.clone(), correction, lambda, want);
    }
    // Next to independence, where O - E has few digits of O
    let table = array![[1_000_001.0, 2_000_000.0], [3_000_000.0, 6_000_000.0]];
    assert_table(
        table.clone(),
        false,
        None,
        (4.999997500001042e-07, 0.9994358106045154),
    );
    assert_table(table, false, g, (4.999997222223802e-07, 0.9994358106201873));
    // The correction does not move a cell past its expected value.
    let table = array![[10.0, 20.0], [30.0, 60.5]];
    let result = chi2_contingency(&table.view(), true, None).expect("a result");
    assert_eq!((result.0, result.1), (0.0, 1.0));
    // Nor does it apply to larger tables.
    let table = array![[10.0, 20.0, 5.0], [30.0, 10.0, 0.0]];
    for lambda in [None, g] {
        let results = [true, false].map(|correction| {
            let r = chi2_contingency(&table.view(), correction, lambda).expect("a result");
            (r.0, r.1, r.2)
        });
        assert_eq!(results[0], results[1]);
    }
}
/// An empty row or column has expected values of 0, and the test is not defined.
#[test]
fn chi2_contingency_refuses_empty_lines() {
    for table in [
        array![[0.0, 0.0], [3.0, 4.0]],
        array![[3.0, 0.0], [4.0, 0.0]],
        array![[0.0, 0.0], [0.0, 0.0]],
    ] {
        for lambda in [None, Some("log-likelihood")] {
            assert!(chi2_contingency(&table.view(), false, lambda).is_err());
        }
    }
    let table = array![[1.0, 2.0], [3.0, 4.0]];
    assert!(chi2_contingency(&table.view(), false, Some("other")).is_err());
}
fn assert_pvalue(result: StatsResult<NonparametricTestResult<f64>>, want: (f64, f64)) {
    let result = result.expect("a result");
    assert_eq!(result.statistic, want.0);
    assert!(
        (result.pvalue / want.1 - 1.0).abs() < 1e-14,
        "{result:?} {want:?}"
    );
}
/// Ties, zeros and the direction of the continuity correction, at every size of the data.
/// Reference values: mpmath with 50 digits, from exact rank sums.
#[test]
fn wilcoxon_signed_rank_matches_reference_values() {
    let d = array![1.0, -2.0, 2.0, 3.0, -3.0, 3.0, 0.0, 5.0, 0.0];
    let zeros = Array1::zeros(9);
    for unit in [1.0, 1e-17, 1e-300, 1e300] {
        let d = &d * unit;
        for (alternative, p) in [
            ("less", 0.8837461530515801),
            ("two-sided", 0.3061360394008035),
            ("greater", 0.15306801970040174),
        ] {
            let result = wilcoxon_signed_rank(&d.view(), &zeros.view(), alternative, true);
            assert_pvalue(result, (7.5, p));
        }
    }
    // W+ is at its expected value: nothing to correct.
    let d = array![1.0, -2.0, -3.0, 4.0];
    let result = wilcoxon_signed_rank(&d.view(), &Array1::zeros(4).view(), "two-sided", true);
    assert_pvalue(result, (5.0, 1.0));
}
#[test]
fn mann_whitney_u_matches_reference_values() {
    let (x, y) = (
        array![1.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        array![2.0, 2.0, 2.0, 3.0, 3.0, 2.0],
    );
    for unit in [1.0, 1e-17] {
        let (x, y) = (&x * unit, &y * unit);
        for (alternative, p) in [
            ("less", 0.0189403567709208),
            ("two-sided", 0.0378807135418416),
            ("greater", 0.9879858779413393),
        ] {
            let result = mann_whitney_u(&x.view(), &y.view(), alternative, true);
            assert_pvalue(result, (6.0, p));
        }
    }
    // The smaller U for both sides, the first sample's for one side
    for (alternative, u) in [("less", 30.0), ("greater", 30.0), ("two-sided", 6.0)] {
        let result = mann_whitney_u(&y.view(), &x.view(), alternative, true);
        assert_eq!(result.expect("a result").statistic, u);
    }
    // U is at its expected value.
    let (x, y) = (array![1.0, 4.0], array![2.0, 3.0]);
    let result = mann_whitney_u(&x.view(), &y.view(), "two-sided", true);
    assert_pvalue(result, (2.0, 1.0));
    // All values equal: 0 / 0 without the correction.
    let result = mann_whitney_u(&y.view(), &y.view(), "two-sided", false);
    assert_pvalue(result, (2.0, 1.0));
    let same = Array1::from_elem(3, 0.1f64);
    let result = mann_whitney_u(&same.view(), &same.view(), "two-sided", false);
    assert!(result.expect("a result").pvalue.is_nan());
}
/// Reference values: mpmath with 50 digits, from exact rank sums.
fn assert_ranks(got: (f64, f64), want: (f64, f64)) {
    assert_eq!(got.0, want.0);
    assert!((got.1 / want.1 - 1.0).abs() < 1e-14, "{got:?} {want:?}");
}

#[test]
fn wilcoxon_with_ties_and_zeros() {
    let d = array![1.0, -2.0, 2.0, 3.0, -3.0, 3.0, 0.0, 5.0, 0.0];
    let zeros = Array1::zeros(9);
    for (method, correction, want) in [
        ("wilcox", false, (7.5, 0.26758390747028604)),
        ("wilcox", true, (7.5, 0.3061360394008035)),
        ("pratt", false, (11.5, 0.25404872925952876)),
        ("pratt", true, (11.5, 0.2799016041223053)),
    ] {
        let result = wilcoxon(&d.view(), &zeros.view(), method, correction);
        assert_ranks(result.expect("a result"), want);
    }
    let d = array![1.0, -2.0, -3.0, 4.0];
    for correction in [true, false] {
        let result = wilcoxon(&d.view(), &Array1::zeros(4).view(), "wilcox", correction);
        assert_ranks(result.expect("a result"), (5.0, 1.0));
    }
}

#[test]
fn wilcoxon_refusals() {
    let (x, y) = (array![1.0, 2.0], array![1.0, 3.0]);
    for method in ["zsplit", "other"] {
        assert!(wilcoxon(&x.view(), &y.view(), method, false).is_err());
    }
    for method in ["wilcox", "pratt"] {
        assert!(wilcoxon(&x.view(), &x.view(), method, false).is_err());
    }
    assert!(wilcoxon(&x.view(), &array![1.0].view(), "wilcox", false).is_err());
}

#[test]
fn mann_whitney_with_ties_on_both_sides() {
    let x = array![1.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let y = array![2.0, 2.0, 2.0, 3.0, 3.0, 2.0];
    let (small, large) = (0.0189403567709208, 0.9879858779413393);
    for (a, b, alternative, p) in [
        (&x, &y, "less", small),
        (&x, &y, "greater", large),
        (&y, &x, "less", large),
        (&y, &x, "greater", small),
        (&x, &y, "two-sided", 0.0378807135418416),
        (&y, &x, "two-sided", 0.0378807135418416),
    ] {
        let result = mann_whitney(&a.view(), &b.view(), alternative, true);
        assert_ranks(result.expect("a result"), (6.0, p));
    }
    assert!(mann_whitney(&x.view(), &y.view(), "other", true).is_err());
}

/// Reference values: mpmath with 50 digits.
#[test]
fn anova_and_tukey_match_reference_values() {
    let groups = [
        array![85.0, 82.0, 78.0, 88.0, 91.0],
        array![76.0, 80.0, 82.0, 84.0, 79.0],
        array![91.0, 89.0, 93.0, 87.0, 90.0],
    ];
    let pairs = [
        (0, 1, 4.6, 0.15597921149820246, false),
        (0, 2, 5.2, 0.10187068756377318, false),
        (1, 2, 9.8, 0.0029945189226704616, true),
    ];
    for (unit, offset) in [
        (1.0, 0.0),
        (2f64.powi(-600), 0.0),
        (2f64.powi(500), 0.0),
        (1.0, 1e12),
    ] {
        let groups = groups.clone().map(|g| g * unit + offset);
        let views = groups.each_ref().map(|g| g.view());
        let views: Vec<_> = views.iter().collect();
        let anova = one_way_anova(&views).expect("a result");
        assert_close(anova.f_statistic, 9.037593984962406);
        assert_close(anova.p_value, 0.004034942722397601);
        assert_eq!((anova.df_treatment, anova.df_error), (2, 12));
        if unit == 1.0 {
            assert_close(anova.ss_treatment, 240.4);
            assert_close(anova.ms_treatment, 120.2);
            assert_close(anova.ss_error, 159.6);
            assert_close(anova.ms_error, 13.3);
            assert_close(anova.ss_total, 400.0);
        }
        for level in [0.05, 0.0031] {
            let tukey = tukey_hsd(&views, level).expect("a result");
            for (got, want) in tukey.iter().zip(pairs) {
                assert_eq!((got.0, got.1, got.4), (want.0, want.1, want.4));
                assert_close(got.2, want.2 * unit);
                assert_close(got.3, want.3);
            }
            assert_eq!(tukey.len(), 3);
        }
        let tukey = tukey_hsd(&views, 0.002).expect("a result");
        assert!(tukey.iter().all(|pair| !pair.4));
    }
}
/// More than six groups, groups of different sizes, and levels other than 5% and 1%.
#[test]
fn tukey_of_many_groups() {
    let groups: Vec<_> = (0..9)
        .map(|j| {
            let n = 2 + j % 3;
            scirs2_core::ndarray::Array1::from_iter((0..n).map(|i| (i * i + j / 8 * 40) as f64))
        })
        .collect();
    let views: Vec<_> = groups.iter().map(|g| g.view()).collect();
    let views: Vec<_> = views.iter().collect();
    let result = tukey_hsd(&views, 0.2).expect("a result");
    assert_eq!(result.len(), 36);
    for (_, j, _, p, significant) in result {
        assert_eq!((p < 1e-6, significant), (j == 8, j == 8));
    }
    for level in [0.0, 1.0, f64::NAN] {
        assert!(tukey_hsd(&views, level).is_err());
    }
}
/// Without any spread the F statistic is infinite, or undefined if all means are equal.
#[test]
fn constant_groups() {
    let (a, b) = (array![0.1, 0.1, 0.1], array![0.3, 0.3]);
    let (a, b) = (a.view(), b.view());
    let result = one_way_anova(&[&a, &b]).expect("a result");
    assert_eq!((result.f_statistic, result.p_value), (f64::INFINITY, 0.0));
    let tukey = tukey_hsd(&[&a, &b], 0.05).expect("a result");
    assert_eq!((tukey[0].3, tukey[0].4), (0.0, true));
    let result = one_way_anova(&[&a, &a]).expect("a result");
    assert!(result.f_statistic.is_nan() && result.p_value.is_nan());
    let tukey = tukey_hsd(&[&a, &a], 0.05).expect("a result");
    assert!(tukey[0].3.is_nan() && !tukey[0].4);
    assert!(one_way_anova(&[&a]).is_err() && tukey_hsd(&[&a], 0.05).is_err());
}
/// The policies of the other t-tests, and what `ttest_ind_from_stats` refuses.
#[test]
fn t_test_policies_and_refusals() {
    let gap = array![5.1, 4.9, f64::NAN, 5.7, 5.5];
    let whole = array![5.1, 4.9, 5.7, 5.5];
    let other = array![4.8, 5.2, 5.1, 4.7, 4.9];
    let side = Alternative::TwoSided;
    let single = |x: &Array1<f64>, policy| ttest_1samp(&x.view(), 5.0, side, policy);
    let two = |x: &Array1<f64>, y: &Array1<f64>, policy| {
        ttest_ind(&x.view(), &y.view(), true, side, policy)
    };
    let want = single(&whole, "propagate").expect("a result");
    let got = single(&gap, "omit").expect("a result");
    assert_eq!(
        (got.statistic, got.df, got.pvalue),
        (want.statistic, 3.0, want.pvalue)
    );
    let want = two(&whole, &other, "raise").expect("a result").pvalue;
    for (x, y) in [(&gap, &other), (&other, &gap)] {
        assert_eq!(two(x, y, "omit").expect("a result").pvalue, want);
        assert!(two(x, y, "propagate").expect("a result").pvalue.is_nan());
        assert!(two(x, y, "raise").is_err() && two(x, y, "other").is_err());
    }
    assert!(single(&gap, "propagate").expect("a result").pvalue.is_nan());
    assert!(single(&gap, "raise").is_err() && single(&whole, "other").is_err());
    let empty = Array1::zeros(0);
    assert!(single(&empty, "omit").is_err() && two(&whole, &empty, "omit").is_err());
    assert!(two(&empty, &whole, "omit").is_err());
    let paired =
        |x: &Array1<f64>, y: &Array1<f64>, policy| ttest_rel(&x.view(), &y.view(), side, policy);
    assert!(paired(&empty, &empty, "omit").is_err() && paired(&whole, &other, "omit").is_err());
    let late = array![1.0, 2.0, 3.0, 4.0, f64::NAN];
    assert!(paired(&other, &late, "raise").is_err());
    assert_eq!(paired(&gap, &late, "omit").expect("a result").df, 2.0);
    let stats = |m: f64, s1, n1, s2, n2| ttest_ind_from_stats(m, s1, n1, 1.0, s2, n2, false, side);
    assert!(stats(1.5, 1.0, 5, 1.0, 5).is_ok());
    for result in [
        stats(1.5, 1.0, 0, 1.0, 5),
        stats(1.5, 1.0, 5, 1.0, 0),
        stats(1.5, 1.0, 1, 1.0, 5),
        stats(1.5, 1.0, 5, 1.0, 1),
        stats(1.5, -1.0, 5, 1.0, 5),
        stats(1.5, 1.0, 5, -1.0, 5),
        stats(1.5, f64::NAN, 5, 1.0, 5),
        stats(1.5, 1.0, 5, f64::NAN, 5),
        stats(f64::NAN, 1.0, 5, 1.0, 5),
    ] {
        assert!(result.is_err());
    }
}

/// The descriptions are the release's for ordinary samples.
#[test]
fn t_test_descriptions_are_unchanged() {
    let (x, y) = (array![1.0, 2.0, 3.0, 6.0], array![2.0, 4.0, 4.5, 7.5]);
    let (x, y) = (x.view(), y.view());
    let side = Alternative::TwoSided;
    let numbers = |r: StatsResult<TTestResult<f64>>| -> (String, Vec<f64>) {
        let info = r.expect("a result").info.expect("a description");
        let (names, values) = info
            .split([',', ' '])
            .filter_map(|part| part.split_once('='))
            .map(|(name, v)| (name.to_string(), v.parse::<f64>().expect("a number")))
            .unzip::<_, _, Vec<_>, Vec<_>>();
        let kind = info.split(':').next().filter(|kind| !kind.contains('='));
        (format!("{kind:?} {names:?}"), values)
    };
    for (got, want) in [
        (
            ttest_1samp(&x, 1.5, side, "omit"),
            release::ttest_1samp(&x, 1.5, side, "omit"),
        ),
        (
            ttest_ind(&x, &y, true, side, "omit"),
            release::ttest_ind(&x, &y, true, side, "omit"),
        ),
        (
            ttest_ind(&x, &y, false, side, "omit"),
            release::ttest_ind(&x, &y, false, side, "omit"),
        ),
        (
            ttest_ind_from_stats(3.0, 2.0, 9, 1.0, 0.5, 4, false, side),
            release::ttest_ind_from_stats(3.0, 2.0, 9, 1.0, 0.5, 4, false, side),
        ),
    ] {
        let (got, want) = (numbers(got), numbers(want));
        assert_eq!(got.0, want.0);
        for (got, want) in got.1.into_iter().zip(want.1) {
            assert_close(got, want);
        }
    }
}

/// Single precision: the double results, rounded.
#[test]
fn single_precision_results_are_rounded_doubles() {
    #[expect(clippy::cast_possible_truncation)]
    let round = |v: f64| v as f32;
    let (x, y) = (array![1f32, 2.0, 2.0, 5.0], array![3f32, 4.5, 6.0, 5.5]);
    let (a, b) = (x.mapv(f64::from), y.mapv(f64::from));
    let side = Alternative::Less;
    let got = ttest_ind(&x.view(), &y.view(), false, side, "raise").expect("a result");
    let want = ttest_ind(&a.view(), &b.view(), false, side, "raise").expect("a result");
    assert_eq!(got.statistic, round(want.statistic));
    assert_eq!((got.df, got.pvalue), (round(want.df), round(want.pvalue)));
    let got = mann_whitney(&x.view(), &y.view(), "less", true).expect("a result");
    let want = mann_whitney(&a.view(), &b.view(), "less", true).expect("a result");
    assert_eq!(got, (round(want.0), round(want.1)));
    let got = wilcoxon(&x.view(), &y.view(), "wilcox", true).expect("a result");
    let want = wilcoxon(&a.view(), &b.view(), "wilcox", true).expect("a result");
    assert_eq!(got, (round(want.0), round(want.1)));
    let got = one_way_anova(&[&x.view(), &y.view()]).expect("a result");
    let want = one_way_anova(&[&a.view(), &b.view()]).expect("a result");
    assert_eq!(
        (got.p_value, got.ss_total),
        (round(want.p_value), round(want.ss_total))
    );
    let got = ChiSquare::new(3f32, 0.0, 1.0).expect("a distribution");
    let want = ChiSquare::new(3f64, 0.0, 1.0).expect("a distribution");
    assert_eq!(
        (got.cdf(2.5), got.sf(2.5)),
        (round(want.cdf(2.5)), round(want.sf(2.5)))
    );
}

/// The rank tests refuse empty samples, pairs of different length and unknown alternatives.
#[test]
fn rank_test_refusals() {
    let (x, y, empty) = (
        array![1.0, 2.0],
        array![2.0, 1.5, 3.0],
        Array1::<f64>::zeros(0),
    );
    let (x, y, empty) = (x.view(), y.view(), empty.view());
    for (a, b) in [(&x, &empty), (&empty, &x)] {
        assert!(mann_whitney(a, b, "less", false).is_err());
        assert!(mann_whitney_u(a, b, "less", false).is_err());
        assert!(wilcoxon(a, b, "pratt", false).is_err());
        assert!(wilcoxon_signed_rank(a, b, "less", false).is_err());
    }
    assert!(wilcoxon_signed_rank(&x, &y, "less", false).is_err());
    assert!(wilcoxon_signed_rank(&x, &x, "less", false).is_err());
    assert!(wilcoxon_signed_rank(&x, &x, "other", false).is_err());
    assert!(mann_whitney_u(&x, &y, "other", false).is_err());
    let r = mann_whitney_u(&x, &y, "greater", false).expect("a result");
    assert_eq!((r.statistic, r.alternative.as_str()), (1.5, "greater"));
    assert_eq!(r.test_name, "Mann-Whitney U test");
    let r = wilcoxon_signed_rank(&x, &array![0.5, 3.0].view(), "less", false).expect("a result");
    assert_eq!(r.test_name, "Wilcoxon signed-rank test");
}

/// Two groups are a t-test: the p-value of Tukey's test at every size of q, and q at the ends.
#[test]
fn tukey_of_two_groups_is_the_t_test() {
    for (n, m) in [(2, 1), (2, 2), (5, 5), (40, 40)] {
        let spread = Array1::from_iter((0..n).map(|i| f64::from(i % 2)));
        for distance in [1e-9, 0.25, 1.0, 16.0, 1e6, 1e60, 1e99, 1e101, 1e200] {
            let other = Array1::from_iter((0..m).map(|i| spread[i] * 0.5 + distance));
            let (a, b) = (spread.view(), other.view());
            let t = ttest_ind(&a, &b, true, Alternative::TwoSided, "raise").expect("a result");
            let tukey = tukey_hsd(&[&a, &b], 0.05).expect("a result")[0];
            let limit = 2e-13 * t.pvalue + f64::MIN_POSITIVE;
            assert!(
                (tukey.3 - t.pvalue).abs() <= limit,
                "{n} {distance}: {} {}",
                tukey.3,
                t.pvalue
            );
            assert_eq!(tukey.4, t.pvalue < 0.05);
        }
    }
    // The spread and the distance have no unit in common in which both are doubles.
    let (near, far) = (array![0.0, 1e-200], array![1e200, 1e200]);
    let pair = tukey_hsd(&[&near.view(), &far.view()], 0.05).expect("a result")[0];
    assert_close(pair.2, 1e200);
    assert_eq!((pair.3, pair.4), (0.0, true));
    let empty = Array1::<f64>::zeros(0);
    let one = array![1.0];
    let (empty, one) = (empty.view(), one.view());
    for groups in [vec![&one, &empty], vec![&one, &one], vec![&one], vec![]] {
        assert!(one_way_anova(&groups).is_err() && tukey_hsd(&groups, 0.05).is_err());
    }
}

/// Only equal values share a rank.
#[test]
fn close_values_are_no_ties() {
    let (x, y) = (array![1e-16, 2e-16, 3e-16], array![4e-16, 5e-16, 6e-16]);
    let (x, y) = (x.view(), y.view());
    let old = release::mann_whitney_u(&x, &y, "less", false).expect("a result");
    let new = mann_whitney_u(&x, &y, "less", false).expect("a result");
    assert_eq!((old.statistic, new.statistic), (4.5, 0.0));
    let ordinary = mann_whitney_u(&(&x * 1e16).view(), &(&y * 1e16).view(), "less", false);
    assert_eq!(new.pvalue, ordinary.expect("a result").pvalue);
}

/// The error says what is wrong with the input, and not what a later step would have made of it.
#[test]
fn refusals_name_the_reason() {
    fn reason<T>(result: StatsResult<T>) -> String {
        result.err().expect("an error").to_string()
    }
    let empty = Array1::<f64>::zeros(0);
    let two = array![1.0, 2.5];
    let (empty, two) = (empty.view(), two.view());
    for (a, b) in [(&two, &empty), (&empty, &two)] {
        for text in [
            reason(wilcoxon(a, b, "wilcox", false)),
            reason(wilcoxon_signed_rank(a, b, "less", false)),
            reason(mann_whitney(a, b, "less", false)),
            reason(mann_whitney_u(a, b, "less", false)),
        ] {
            assert!(text.contains("cannot be empty"), "{text}");
        }
    }
    let text = reason(wilcoxon(&two, &two, "zsplit", false));
    assert!(text.contains("not implemented"), "{text}");
    let text = reason(one_way_anova(&[&two, &empty]));
    assert!(text.contains("Group 2 is empty"), "{text}");
    for line in [array![[1, 2, 3]], array![[1], [2], [3]]] {
        let text = reason(chi2_independence::<f64, i32>(&line.view()));
        assert!(text.contains("at least 2 rows and 2 columns"), "{text}");
        let line = line.mapv(f64::from);
        let text = reason(chi2_contingency(&line.view(), false, None));
        assert!(text.contains("at least 2x2"), "{text}");
    }
    for wide in [array![[1, 2, 3], [4, 5, 6]], array![[1, 2], [3, 4], [5, 6]]] {
        let text = reason(chi2_yates::<f64, i32>(&wide.view()));
        assert!(text.contains("requires a 2x2"), "{text}");
    }
    let side = Alternative::TwoSided;
    for sizes in [(0, 5), (5, 0)] {
        let result = ttest_ind_from_stats(1.0, 1.0, sizes.0, 2.0, 1.0, sizes.1, true, side);
        assert!(reason(result).contains("Sample sizes"));
    }
}

/// Yates's correction is for tables of 2 by 2 only, in either direction, and only if asked for.
#[test]
fn the_correction_is_for_two_by_two_tables() {
    let table = array![[10.0, 20.0], [30.0, 10.0], [5.0, 8.0]];
    for table in [table.clone(), table.t().to_owned()] {
        let results = [true, false].map(|correction| {
            chi2_contingency(&table.view(), correction, None)
                .expect("a result")
                .0
        });
        assert_eq!(results[0], results[1]);
    }
}

/// The smallest samples and constant ones in Welch's test. Reference values: mpmath with 50 digits.
#[test]
fn welch_of_small_and_constant_samples() {
    let (pair, constant) = (array![1.0, 2.0], array![4.0, 4.0, 4.0]);
    let three = array![4.0, 5.0, 9.0];
    for (a, b, want) in [
        (&pair, &constant, [-5.0, 1.0, 0.12566591637800237]),
        (&constant, &pair, [5.0, 1.0, 0.12566591637800237]),
        (
            &pair,
            &three,
            [-2.799769575772148, 2.396508728179551, 0.08770060663486319],
        ),
        (
            &three,
            &pair,
            [2.799769575772148, 2.396508728179551, 0.08770060663486319],
        ),
    ] {
        let result = ttest_ind(&a.view(), &b.view(), false, Alternative::TwoSided, "raise");
        assert_t(result, want);
    }
    let side = Alternative::TwoSided;
    let result = ttest_ind_from_stats(1.5, 0.0, 4, 1.0, 0.0, 5, true, side).expect("a result");
    assert_eq!((result.statistic, result.pvalue), (f64::INFINITY, 0.0));
}

/// Pairs next to the largest number, whose differences overflow.
#[test]
fn pairs_of_the_largest_numbers() {
    let unit = 2f64.powi(1022);
    let x = array![3.0, -3.0, 3.5, 2.0] * unit;
    let y = array![-3.0, -2.0, -3.5, 1.0] * unit;
    let result = ttest_rel(&x.view(), &y.view(), Alternative::TwoSided, "raise");
    assert_t(result, [1.682974222808202, 3.0, 0.190969656102387]);
    let (x, y) = (&x / 16.0, &y / 16.0);
    let result = ttest_rel(&x.view(), &y.view(), Alternative::TwoSided, "raise").expect("a result");
    let mean = result.info.expect("a description");
    let mean = mean
        .split("mean_diff=")
        .nth(1)
        .and_then(|v| v.split(',').next());
    assert_close(
        mean.and_then(|v| v.parse().ok()).expect("a number"),
        3.25 / 16.0 * unit,
    );
}

/// A p-value that equals the level is not below it.
#[test]
fn the_level_itself_is_not_significant() {
    let (a, b, c) = (
        array![1.0, 2.0, 3.0],
        array![2.0, 4.0, 5.0],
        array![1.0, 1.5],
    );
    let views = [a.view(), b.view(), c.view()];
    let views: Vec<_> = views.iter().collect();
    let p: f64 = tukey_hsd(&views, 0.5).expect("a result")[0].3;
    assert!(!tukey_hsd(&views, p).expect("a result")[0].4);
    assert!(tukey_hsd(&views, p.next_up()).expect("a result")[0].4);
}
