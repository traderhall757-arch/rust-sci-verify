//! The rank tests of several groups, the two-sample Kolmogorov-Smirnov tests, the omnibus test of normality, the log-rank tests, the G test of conditional
//! independence and the Hausman test of `scirs2_stats_fix` (the sixth patch in `fixes/scirs2-stats/`) on the datasets
//! of scirs2-stats.

use harness::{Check, FunctionResult};
use scirs2_core::ndarray::ArrayView1;
use scirs2_stats::causal::conditional_independence::ConditionalIndependenceTest;
use scirs2_stats_fix::causal::conditional_independence::GSquaredTest;
use scirs2_stats_fix::nonparametric::{self, friedman_test, kruskal_wallis_h};
use scirs2_stats_fix::panel::random_effects::HausmanTest;
use scirs2_stats_fix::survival::KaplanMeier;
use scirs2_stats_fix::survival::legacy::LogRankTest;
use scirs2_stats_fix::tests::nonparametric::{friedman, kruskal_wallis};
use scirs2_stats_fix::tests::normality::{dagostino_k2, ks_2samp};

use crate::more_tests::{
    censored, groups, hausman, large_sample_ks, named, observations, observed_tables,
    one_sample_test, subjects, two_sample_ks, whole_degrees_of_freedom,
};

/// The p-values multiply the rounding errors of the statistics by up to their own logarithm; the tolerances are 5e-13 to
/// 5e-12.
pub(crate) fn tests() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::tests::nonparametric::kruskal_wallis",
            dataset: "kruskal",
            expected: &[],
        }
        .run(|p| groups(p, |x| kruskal_wallis(x))),
        Check {
            function: "scirs2_stats_fix::nonparametric::kruskal_wallis_h",
            dataset: "kruskal",
            expected: &[],
        }
        .run(|p| groups(p, |x| named(kruskal_wallis_h(x)))),
        Check {
            function: "scirs2_stats_fix::tests::nonparametric::friedman",
            dataset: "friedmanchisquare",
            expected: &[],
        }
        .run(|p| subjects(p, |x| friedman(x))),
        Check {
            function: "scirs2_stats_fix::nonparametric::friedman_test",
            dataset: "friedmanchisquare",
            expected: &[],
        }
        .run(|p| subjects(p, |x| named(friedman_test(x)))),
        Check {
            function: "scirs2_stats_fix::causal::conditional_independence::GSquaredTest",
            dataset: "chi2_contingency_g",
            expected: &[],
        }
        .run_on(observed_tables(), |p| {
            observations(p, |data| GSquaredTest::new(0.05, 0).test(0, 1, &[], data))
        }),
        Check {
            function: "scirs2_stats_fix::panel::random_effects::HausmanTest::test",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run_on(whole_degrees_of_freedom(), |p| {
            hausman(p, HausmanTest::test)
        }),
        Check {
            function: "scirs2_stats_fix::tests::normality::ks_2samp",
            dataset: "ks_2samp",
            expected: &[],
        }
        .run_on(large_sample_ks(), |p| {
            two_sample_ks(p, ["less", "greater"], |x, y, a| ks_2samp(x, y, a))
        }),
        Check {
            function: "scirs2_stats_fix::nonparametric::ks_2samp",
            dataset: "ks_2samp",
            expected: &[],
        }
        // Its names for the one-sided alternatives are the other way round.
        .run_on(large_sample_ks(), |p| {
            two_sample_ks(p, ["greater", "less"], |x, y, a| {
                named(nonparametric::ks_2samp(x, y, a))
            })
        }),
    ];
    (1.5e-14, results)
}

/// The log-rank tests, whose sums run over up to 350 times; the tolerance is 1e-12.
pub(crate) fn log_rank_tests() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::survival::legacy::LogRankTest::compare_two_groups",
            dataset: "logrank",
            expected: &[],
        }
        .run(|p| {
            censored(p, |[t1, t2], [e1, e2]| {
                let [t1, t2] = [t1, t2].map(ArrayView1::from);
                LogRankTest::compare_two_groups(t1, ArrayView1::from(e1), t2, ArrayView1::from(e2))
            })
        }),
        Check {
            function: "scirs2_stats_fix::survival::KaplanMeier::log_rank_test",
            dataset: "logrank",
            expected: &[],
        }
        .run(|p| {
            censored(p, |[t1, t2], [e1, e2]| {
                KaplanMeier::log_rank_test(t1, e1, t2, e2)
            })
        }),
    ];
    (6e-14, results)
}

/// The omnibus test, whose kurtosis score is a difference; the tolerance is 2e-12.
pub(crate) fn omnibus_test() -> (f64, Vec<FunctionResult>) {
    let results = vec![
        Check {
            function: "scirs2_stats_fix::tests::normality::dagostino_k2",
            dataset: "normaltest",
            expected: &[],
        }
        .run(|p| one_sample_test(p, |x| dagostino_k2(x))),
    ];
    (6.1e-13, results)
}

mod elsewhere {
    #![expect(clippy::float_cmp, reason = "exact results are meant")]

    use super::*;
    use crate::more_tests::estimates;
    use scirs2_core::ndarray::{Array1, Array2, Axis, array, concatenate, stack};
    use scirs2_stats::error::StatsResult;

    #[track_caller]
    fn close(got: f64, want: f64) {
        assert!((got - want).abs() <= 1e-14 * want.abs(), "{got:e} {want:e}");
    }

    fn refusal<T>(r: StatsResult<T>) -> String {
        r.err().expect("an error").to_string()
    }

    /// Reference values: mpmath with 60 digits. z = 1 stands between the two series of Kolmogorov's distribution, and
    /// the last terms of both count there.
    #[test]
    fn two_samples_apart() {
        for (n1, n2, p) in [
            (2_u8, 2, 0.2699996716773545),
            (1, 20, 0.29673421491026464),
            (200, 1, 0.272679115725742),
        ] {
            let x: Array1<f64> = (0..n1).map(f64::from).collect();
            let y: Array1<f64> = (0..n2).map(|i| f64::from(i) + 1000.0).collect();
            let (d, got) = ks_2samp(&x.view(), &y.view(), "two-sided").expect("a test");
            assert_eq!(d, 1.0);
            close(got, p);
            let r = nonparametric::ks_2samp(&y.view(), &x.view(), "two-sided").expect("a test");
            assert_eq!([r.statistic, r.pvalue], [d, got]);
        }
        let (x, y) = (array![1.0, 2.0], array![3.0, 4.0, 5.0, 6.0, 7.0]);
        for (a, b, less, greater) in [
            (&x, &y, (0.0, 1.0), (1.0, 0.0243728440732796)),
            (&y, &x, (1.0, 0.0243728440732796), (0.0, 1.0)),
        ] {
            let got = |alternative| ks_2samp(&a.view(), &b.view(), alternative).expect("a test");
            for (got, want) in [(got("less"), less), (got("greater"), greater)] {
                assert_eq!(got.0, want.0);
                close(got.1, want.1);
            }
            let r = nonparametric::ks_2samp(&a.view(), &b.view(), "less").expect("a test");
            assert_eq!((r.statistic, r.pvalue), got("greater"));
        }
        let narrow = x.mapv(|v: f64| v as f32);
        assert_eq!(
            ks_2samp(&narrow.view(), &narrow.view(), "less").expect("a test"),
            (0.0, 1.0)
        );
    }

    /// No statistic exists for a value that is no number.
    #[test]
    fn not_a_number() {
        let (x, y, z) = (
            array![1.0, 5.0, 3.0],
            array![2.0, f64::NAN, 9.0],
            array![4.0, 8.0, 7.0],
        );
        for (a, b) in [(&x, &y), (&y, &x)] {
            let (d, p) = ks_2samp(&a.view(), &b.view(), "two-sided").expect("a test");
            assert!(d.is_nan() && p.is_nan());
        }
        let (h, p) = kruskal_wallis(&[x.view(), y.view(), z.view()]).expect("a test");
        assert!(h.is_nan() && p.is_nan());
        let rows = stack(Axis(0), &[x.view(), y.view(), z.view()]).expect("a table");
        let (h, p) = friedman(&rows.view()).expect("a test");
        assert!(h.is_nan() && p.is_nan());
    }

    #[test]
    fn samples_are_refused_as_before() {
        let (x, none) = (array![1.0, 2.0], Array1::<f64>::zeros(0));
        assert!(refusal(ks_2samp(&none.view(), &x.view(), "less")).contains("First sample"));
        assert!(refusal(ks_2samp(&x.view(), &none.view(), "less")).contains("Second sample"));
        assert!(refusal(ks_2samp(&x.view(), &x.view(), "both")).contains("both"));
        for (a, b, alternative, text) in [
            (&none, &x, "less", "empty"),
            (&x, &none, "less", "empty"),
            (&x, &x, "both", "got 'both'"),
        ] {
            let e = refusal(nonparametric::ks_2samp(&a.view(), &b.view(), alternative));
            assert!(e.contains(text), "{e}");
        }
        for (groups, text) in [
            (vec![x.view()], "t least"),
            (vec![x.view(), none.view()], "Sample 1 is empty"),
        ] {
            assert!(refusal(kruskal_wallis(&groups)).contains(text));
            assert!(refusal(kruskal_wallis_h(&groups)).contains(text));
        }
        for shape in [(1, 3), (3, 1), (1, 1), (0, 0)] {
            let table = Array2::<f64>::zeros(shape);
            assert!(refusal(friedman(&table.view())).contains("t least 2 subjects"));
            assert!(refusal(friedman_test(&table.view())).contains("t least 2 subjects"));
        }
        assert!(refusal(dagostino_k2(&none.view())).contains("empty"));
        let ramp = |n| Array1::from_shape_fn(n, |i| i as f64);
        assert!(refusal(dagostino_k2(&ramp(19).view())).contains("at least 20"));
        assert!(refusal(dagostino_k2(&Array1::<f64>::ones(20).view())).contains("zero variance"));
        assert!(dagostino_k2(&ramp(20).view()).is_ok());
    }

    /// Two groups, two treatments and two subjects are enough.
    #[test]
    fn smallest_tests() {
        // The ranks 1 and 2 against 3 and 4: H = 12 / 5; p by mpmath
        let (x, y) = (array![1.0, 2.0], array![3.0, 4.0]);
        let (h, p) = kruskal_wallis(&[x.view(), y.view()]).expect("a test");
        close(h, 2.4);
        close(p, 0.1213352503584821);
        let r = kruskal_wallis_h(&[x.view(), y.view()]).expect("a test");
        assert_eq!((r.statistic, r.pvalue), (h, p));
        assert_eq!(
            [r.test_name.as_str(), r.alternative.as_str()],
            ["Kruskal-Wallis H test", "not all medians are equal"]
        );
        let table = array![[1.0, 2.0], [3.0, 4.0]];
        let (chi2, p) = friedman(&table.view()).expect("a test");
        close(chi2, 2.0);
        close(p, 0.15729920705028513);
        let r = friedman_test(&table.view()).expect("a test");
        assert_eq!((r.statistic, r.pvalue), (chi2, p));
        assert_eq!(
            [r.test_name.as_str(), r.alternative.as_str()],
            ["Friedman test", "not all treatment effects are equal"]
        );
    }

    /// A difference is only there where someone died; without a death the tests find none.
    #[test]
    fn survival_without_deaths_and_wrong_shapes() {
        let (t1, t2) = ([1.0, 2.0, 3.0], [2.0, 5.0]);
        let legacy = |t1: &[f64], e1: &[bool], t2: &[f64], e2: &[bool]| {
            let [t1, t2] = [t1, t2].map(ArrayView1::from);
            LogRankTest::compare_two_groups(t1, ArrayView1::from(e1), t2, ArrayView1::from(e2))
        };
        for f in [
            &legacy as &dyn Fn(&[f64], &[bool], &[f64], &[bool]) -> _,
            &KaplanMeier::log_rank_test,
        ] {
            assert_eq!(
                f(&t1, &[false; 3], &t2, &[false; 2]).expect("a test"),
                (0.0, 1.0)
            );
            // One group alone is left at the second death: it adds nothing.
            let (chi2, p) = f(&[1.0], &[true], &[2.0], &[true]).expect("a test");
            close(chi2, 1.0);
            close(p, 0.3173105078629141);
            for (e1, e2) in [(2, 2), (3, 1)] {
                let e = refusal(f(&t1, &[true; 3][..e1], &t2, &[true; 2][..e2]));
                assert!(e.contains("length"), "{e}");
            }
        }
        assert!(
            refusal(KaplanMeier::log_rank_test(&[], &[], &t2, &[true; 2])).contains("at least one")
        );
        assert!(
            refusal(KaplanMeier::log_rank_test(&t1, &[true; 3], &[], &[])).contains("at least one")
        );
        for (a, b, name) in [
            (f64::NAN, 1.0, "durations1"),
            (1.0, f64::INFINITY, "durations2"),
        ] {
            assert!(refusal(legacy(&[a], &[true], &[b], &[true])).contains(name));
        }
    }

    /// The observations of tables, one for each value of a third variable; reference values: mpmath with 60 digits.
    #[test]
    fn conditional_independence() {
        let tables: [&[&[usize]]; 2] = [&[&[5, 2, 0], &[3, 6, 1]], &[&[4, 4], &[1, 7]]];
        let mut rows = Vec::new();
        for (z, table) in tables.iter().enumerate() {
            for (x, line) in table.iter().enumerate() {
                for (y, count) in line.iter().enumerate() {
                    // The levels are not 0, 1, ..., and the columns stand in another order.
                    rows.extend([y as f64 * 2.0, 7.0 - z as f64, x as f64 - 1.0].repeat(*count));
                }
            }
        }
        let data = Array2::from_shape_vec((rows.len() / 3, 3), rows).expect("three columns");
        let test = |alpha, z: &[usize]| {
            GSquaredTest::new(alpha, 0)
                .test(2, 0, z, data.view())
                .expect("a test")
        };
        let r = test(0.05, &[1]);
        close(r.statistic, 6.208522143533131);
        close(r.p_value, 0.18410751857659138);
        assert!(
            !r.reject && !test(r.p_value.next_down(), &[1]).reject && test(r.p_value, &[1]).reject
        );
        // A level of the third variable with one kind of observation adds nothing, but has its degrees of freedom.
        let more = Array2::from_shape_fn((9, 3), |(_, j)| [0.0, 1.0, -1.0][j]);
        let more = concatenate![Axis(0), data, more];
        let r = GSquaredTest::new(0.05, 0)
            .test(2, 0, &[1], more.view())
            .expect("a test");
        close(r.statistic, 6.208522143533131);
        let first = data.view().split_at(Axis(0), 17).0;
        let r = GSquaredTest::new(0.2, 0)
            .test(2, 0, &[], first)
            .expect("a test");
        close(r.statistic, 3.4524356268274);
        close(r.p_value, 0.17795620230838305);
        assert!(r.reject);
        // One level only: nothing to test.
        let r = GSquaredTest::new(0.05, 0)
            .test(1, 0, &[], first)
            .expect("a test");
        assert_eq!((r.statistic, r.p_value, r.reject), (0.0, 1.0, false));
    }

    /// Bins of equal width, whose last one has both of its ends.
    #[test]
    fn bins() {
        let v = [
            -3.0, -2.1, -1.0, -0.9, 0.2, 1.9, 2.0, 3.1, 4.9, 5.0, 6.9, 9.0,
        ];
        // The bins of width 4 and 3 that start at -3
        let bin = |v: f64, k: f64| ((v + 3.0) / (12.0 / k)).floor().min(k - 1.0);
        for k in [3_u8, 4] {
            let data =
                Array2::from_shape_fn((12, 2), |(i, j)| if j == 0 { v[i] } else { v[i * 5 % 12] });
            let binned = data.mapv(|v| bin(v, f64::from(k)));
            let got = GSquaredTest::new(0.05, k.into())
                .test(0, 1, &[], data.view())
                .expect("a test");
            let want = GSquaredTest::new(0.05, 0)
                .test(0, 1, &[], binned.view())
                .expect("a test");
            assert!(want.statistic > 0.1);
            assert_eq!((got.statistic, got.p_value), (want.statistic, want.p_value));
        }
    }

    /// The estimates 2 and 0.5 with the variances 1 and 0.5 against 1 and 1 with 0.25 and 0.0625: by hand and mpmath.
    #[test]
    fn hausman_with_two_coefficients() {
        let (fixed, random) = estimates(
            [array![2.0, 0.5], array![1.0, 0.5_f64.sqrt()]],
            [array![1.0, 1.0], array![0.5, 0.25]],
        );
        let r = HausmanTest::test(&fixed, &random).expect("a test");
        close(r.h_stat, 1.9047619047619047);
        close(r.p_value, 0.38582130682912413);
        assert_eq!(r.df, 2);
        assert_eq!(r.coeff_diff, array![1.0, -0.5]);
        // A variance that is not positive counts as 1e-10.
        for se in [0.5, 1.0] {
            let (fixed, random) = estimates([array![1e-5], array![se]], [array![0.0], array![1.0]]);
            let r = HausmanTest::test(&fixed, &random).expect("a test");
            close(r.h_stat, 1.0);
            close(r.p_value, 0.3173105078629141);
        }
        let (fixed, random) = estimates(
            [array![1.0], array![1.0]],
            [array![1.0, 2.0], array![0.0, 0.0]],
        );
        assert!(
            refusal(HausmanTest::test(&fixed, &random))
                .contains("FE has 1 coefficients but RE has 2")
        );
    }
}
