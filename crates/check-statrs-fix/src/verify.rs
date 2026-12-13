//! The fix in `fixes/statrs/` (`statrs_fix`) on the same data as the statrs
//! originals it replaces.

use harness::{Check, Dataset, Expected, Outcome, finish, workspace_root};
use statrs::distribution::ContinuousCDF;
use statrs_fix::distribution::{LogNormal, Normal, normal};
use statrs_fix::function::{erf, gamma};
use statrs_fix::stats_tests::chisquare::chisquare;
use statrs_fix::stats_tests::mannwhitneyu::mannwhitneyu;
use statrs_fix::stats_tests::skewtest::skewtest;
use statrs_fix::stats_tests::ttest_onesample::ttest_onesample;

use crate::expected;
use crate::watchdog::Watchdog;

use statrs::stats_tests::mannwhitneyu::MannWhitneyUMethod;
use statrs::stats_tests::{Alternative, NaNPolicy};

/// The log-normal distribution with location `mu` and scale `sigma`.
fn lognormal(mu: f64, sigma: f64) -> LogNormal {
    LogNormal::new(mu, sigma).expect("valid parameters")
}

// The helpers below are copies of those in `crates/check-statrs/src/verify.rs`.

/// The alternative hypothesis coded as in the reference data: -1 less,
/// 0 two-sided, 1 greater.
fn alternative(code: f64) -> Alternative {
    match code {
        -1.0 => Alternative::Less,
        0.0 => Alternative::TwoSided,
        1.0 => Alternative::Greater,
        _ => panic!("alternative code {code}"),
    }
}

/// The Mann-Whitney method of a point's method code (see the dataset header).
fn mwu_method(code: f64) -> MannWhitneyUMethod {
    match code {
        0.0 => MannWhitneyUMethod::Automatic,
        1.0 => MannWhitneyUMethod::Exact,
        2.0 => MannWhitneyUMethod::AsymptoticInclContinuityCorrection,
        3.0 => MannWhitneyUMethod::AsymptoticExclContinuityCorrection,
        _ => panic!("method code {code}"),
    }
}

/// Turns a test's `(statistic, p-value)` result into the two outputs.
fn statistic_and_pvalue<E: std::fmt::Debug>(r: Result<(f64, f64), E>) -> Outcome {
    match r {
        Ok((statistic, pvalue)) => Outcome::Value(vec![vec![statistic], vec![pvalue]]),
        Err(e) => Outcome::Error(format!("{e:?}")),
    }
}

/// The counts of a chisquare point (whole numbers in the data).
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "the counts are whole numbers from 0 to about 1e6"
)]
fn counts(p: &harness::Point) -> Vec<usize> {
    p.inputs["f_obs"].iter().map(|&c| c as usize).collect()
}

/// The `ddof` of a chisquare point (0 or 1 in the data).
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "ddof is 0 or 1"
)]
fn ddof(p: &harness::Point) -> usize {
    p.scalar("ddof") as usize
}

/// The points of the chisquare dataset whose expected frequencies are all
/// equal, the ones statrs assumes when `f_exp` is `None`. The report counts
/// only these points, and its grid line says so.
fn equal_expected() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "chisquare").unwrap_or_else(|e| panic!("chisquare: {e}"));
    // Exactly equal: the generator gives every category the same double.
    data.points.retain(|p| {
        let first = p.inputs["f_exp"][0].to_bits();
        p.inputs["f_exp"].iter().all(|e| e.to_bits() == first)
    });
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the chisquare grid with equal expected frequencies, {} of its points, \
         run with f_exp = None. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

#[test]
fn statrs_fix_matches_reference() {
    let dog = Watchdog::start("statrs_fix_matches_reference");
    let results = [
        Check {
            function: "statrs_fix::function::erf::erf",
            dataset: "erf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(erf::erf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::erf::erfc",
            dataset: "erfc",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(erf::erfc(p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::digamma",
            dataset: "digamma",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::digamma(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::normal::cdf_unchecked",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(normal::cdf_unchecked(p.scalar("x"), 0.0, 1.0)))),
        Check {
            function: "statrs_fix::distribution::normal::sf_unchecked",
            dataset: "norm_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(normal::sf_unchecked(p.scalar("x"), 0.0, 1.0)))),
        // `Normal::new(0, 1).cdf`.
        Check {
            function: "statrs_fix::distribution::Normal::new",
            dataset: "norm_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let n = Normal::new(0.0, 1.0).expect("valid parameters");
                Outcome::scalar(n.cdf(p.scalar("x")))
            })
        }),
        // `Normal::standard().sf`.
        Check {
            function: "statrs_fix::distribution::Normal::standard",
            dataset: "norm_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(Normal::standard().sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::LogNormal::cdf",
            dataset: "lognorm_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(lognormal(p.scalar("mu"), p.scalar("sigma")).cdf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::LogNormal::sf",
            dataset: "lognorm_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(lognormal(p.scalar("mu"), p.scalar("sigma")).sf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::ttest_onesample::ttest_onesample",
            dataset: "ttest_1samp",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(ttest_onesample(
                    p.inputs["x"].clone(),
                    p.scalar("mu"),
                    alternative(p.scalar("alternative")),
                    NaNPolicy::Error,
                ))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::chisquare::chisquare",
            dataset: "chisquare",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(chisquare(
                    &counts(p),
                    Some(&p.inputs["f_exp"]),
                    Some(ddof(p)),
                ))
            })
        }),
        // The same function with its default, equal expected frequencies.
        Check {
            function: "statrs_fix::stats_tests::chisquare::chisquare",
            dataset: "chisquare",
            expected: &[],
        }
        .run_on(equal_expected(), |p| {
            dog.time(|| statistic_and_pvalue(chisquare(&counts(p), None, Some(ddof(p)))))
        }),
        Check {
            function: "statrs_fix::stats_tests::skewtest::skewtest",
            dataset: "skewtest",
            // The patch does not touch skewtest's own causes (finding 029);
            // the 100 points of finding 009 that it failed through `erfc`
            // pass.
            expected: &[Expected {
                finding: "029-statrs-skewtest",
                points: expected::SKEWTEST,
            }],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(skewtest(
                    p.inputs["x"].clone(),
                    alternative(p.scalar("alternative")),
                    NaNPolicy::Error,
                ))
            })
        }),
        Check {
            function: "statrs_fix::stats_tests::mannwhitneyu::mannwhitneyu",
            dataset: "mannwhitneyu",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                statistic_and_pvalue(mannwhitneyu(
                    &p.inputs["x"],
                    &p.inputs["y"],
                    mwu_method(p.scalar("method")),
                    alternative(p.scalar("alternative")),
                ))
            })
        }),
    ];
    finish("statrs-fix", &results);
    // The worst relative error on the points that pass, per check, rounded
    // up: the verified accuracy documented in `statrs_fix`. They notice a
    // loss of accuracy that the dataset tolerances would not (`erfc` with
    // the old interval constants: 1.0e-10 on `erfc`; tolerance 1e-13).
    let bounds = [
        3e-16, 4e-16, 8e-15, 3e-13, 3e-13, 3e-13, 3e-13, 2e-13, 2e-13, 2e-12, 2e-13, 2e-13, 1e-12,
        3e-15,
    ];
    assert_eq!(results.len(), bounds.len());
    for (result, bound) in results.iter().zip(bounds) {
        let worst = result
            .points
            .iter()
            .filter(|p| !p.verdict.is_crate_failure())
            .map(|p| p.error)
            .fold(0.0, f64::max);
        assert!(
            worst <= bound,
            "{} on {}: worst relative error {worst:e} > {bound:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// Where the patch changes nothing, the copies must answer exactly as statrs
/// does: the errors, the NaN policies, the special values and parameters
/// that the reference data does not reach (non-standard normals, `ddof`
/// left out, `min`, `max`, `default`).
#[test]
fn statrs_fix_agrees_with_statrs_where_unchanged() {
    // One watched call: it makes a few dozen calls of milliseconds.
    Watchdog::start("statrs_fix_agrees_with_statrs_where_unchanged").time(agree_where_unchanged);
}

/// The body of [`statrs_fix_agrees_with_statrs_where_unchanged`].
fn agree_where_unchanged() {
    use statrs::distribution::{LogNormal as UpLogNormal, Normal as UpNormal};
    use statrs::statistics::{Max, Min};
    use statrs::stats_tests::Alternative;
    use statrs::stats_tests::chisquare::chisquare as up_chisquare;
    use statrs::stats_tests::mannwhitneyu::{MannWhitneyUMethod, mannwhitneyu as up_mannwhitneyu};
    use statrs::stats_tests::skewtest::skewtest as up_skewtest;
    use statrs::stats_tests::ttest_onesample::ttest_onesample as up_ttest;

    /// Equal, with NaN equal to NaN.
    fn same(a: f64, b: f64) -> bool {
        a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
    }

    // Special values of erf and erfc, and erf's two series below 0.5.
    for x in [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        0.0,
        -0.0,
        1e-11,
        -1e-11,
        0.3,
        -0.3,
    ] {
        assert!(same(erf::erf(x), statrs::function::erf::erf(x)), "erf({x})");
    }
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.3, -0.3] {
        assert!(
            same(erf::erfc(x), statrs::function::erf::erfc(x)),
            "erfc({x})"
        );
    }
    // digamma away from its root and from x < 0, where the patch changes
    // nothing.
    for x in [
        f64::NAN,
        f64::NEG_INFINITY,
        f64::INFINITY,
        0.0,
        -1.0,
        -7.0,
        1e-7,
        0.5,
        2.0,
        20.0,
    ] {
        assert!(
            same(gamma::digamma(x), statrs::function::gamma::digamma(x)),
            "digamma({x})"
        );
    }

    // Normal and LogNormal: parameter errors, other parameters, min and max.
    for (m, s) in [(f64::NAN, 1.0), (0.0, f64::NAN), (0.0, 0.0), (0.0, -1.0)] {
        assert_eq!(Normal::new(m, s).err(), UpNormal::new(m, s).err());
        assert_eq!(LogNormal::new(m, s).err(), UpLogNormal::new(m, s).err());
    }
    let (fix, up) = (
        Normal::new(1.5, 2.5).unwrap(),
        UpNormal::new(1.5, 2.5).unwrap(),
    );
    let (fix_ln, up_ln) = (
        LogNormal::new(0.5, 0.75).unwrap(),
        UpLogNormal::new(0.5, 0.75).unwrap(),
    );
    for x in [
        f64::NEG_INFINITY,
        -1.0,
        0.0,
        0.25,
        1.5,
        4.0,
        f64::INFINITY,
        f64::NAN,
    ] {
        for (got, want) in [
            (fix.cdf(x), up.cdf(x)),
            (fix.sf(x), up.sf(x)),
            (fix_ln.cdf(x), up_ln.cdf(x)),
            (fix_ln.sf(x), up_ln.sf(x)),
        ] {
            assert!(
                same(got, want) || (got - want).abs() <= 1e-9 * want.abs(),
                "{got} != {want} at {x}"
            );
        }
    }
    assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
    assert!(same(fix_ln.min(), up_ln.min()) && same(fix_ln.max(), up_ln.max()));
    assert_eq!(Normal::default(), Normal::standard());

    // The tests' errors and NaN policies.
    let with_nan = vec![1.0, f64::NAN, 2.0, 4.0, 3.0, 8.0, 5.0, 9.0, 6.0, 0.5];
    for policy in [NaNPolicy::Propogate, NaNPolicy::Error, NaNPolicy::Emit] {
        let (fix, up) = (
            ttest_onesample(with_nan.clone(), 2.0, Alternative::Less, policy),
            up_ttest(with_nan.clone(), 2.0, Alternative::Less, policy),
        );
        assert_eq!(fix.map(|(t, _)| t.to_bits()), up.map(|(t, _)| t.to_bits()));
        let (fix, up) = (
            skewtest(with_nan.clone(), Alternative::Less, policy),
            up_skewtest(with_nan.clone(), Alternative::Less, policy),
        );
        assert_eq!(fix.map(|(z, _)| z.to_bits()), up.map(|(z, _)| z.to_bits()));
    }
    for short in [vec![1.0], vec![1.0, f64::NAN]] {
        assert_eq!(
            ttest_onesample(short.clone(), 0.0, Alternative::TwoSided, NaNPolicy::Emit).err(),
            up_ttest(short, 0.0, Alternative::TwoSided, NaNPolicy::Emit).err()
        );
    }
    let seven = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
    assert_eq!(
        skewtest(seven.clone(), Alternative::TwoSided, NaNPolicy::Error).err(),
        up_skewtest(seven, Alternative::TwoSided, NaNPolicy::Error).err()
    );
    let obs = [10, 20, 30];
    for (f_exp, ddof) in [
        (None, None),
        (None, Some(1)),
        (None, Some(2)),
        (Some(&[10.0, 20.0][..]), None),
        (Some(&[10.0, 20.0, 31.0][..]), None),
    ] {
        let (fix, up) = (
            chisquare(&obs, f_exp, ddof),
            up_chisquare(&obs, f_exp, ddof),
        );
        assert_eq!(fix.map(|(c, _)| c.to_bits()), up.map(|(c, _)| c.to_bits()));
    }
    assert_eq!(
        chisquare(&[5], None, None).err(),
        up_chisquare(&[5], None, None).err()
    );
    let x = [1.0, 2.0, f64::NAN];
    for (x, y) in [
        (&[][..], &[1.0][..]),
        (&[1.0][..], &[][..]),
        (&x[..], &[1.0][..]),
        (&[1.0, 2.0][..], &[2.0, 3.0][..]),
    ] {
        assert_eq!(
            mannwhitneyu(x, y, MannWhitneyUMethod::Exact, Alternative::TwoSided).err(),
            up_mannwhitneyu(x, y, MannWhitneyUMethod::Exact, Alternative::TwoSided).err()
        );
    }
}
