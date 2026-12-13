//! The fix in `fixes/statrs/` (`statrs_fix`) on the same data as the statrs
//! originals it replaces.

use harness::{Check, Dataset, Expected, Outcome, finish, workspace_root};
use statrs::distribution::{ContinuousCDF, DiscreteCDF};
use statrs_fix::distribution::{
    Beta, Binomial, Chi, ChiSquared, Erlang, FisherSnedecor, Gamma, InverseGamma, LogNormal,
    NegativeBinomial, Normal, Poisson, StudentsT, normal,
};
use statrs_fix::function::{beta, erf, gamma};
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

/// The gamma distribution with shape `a` and rate 1 (the reference data's
/// parametrisation).
fn gamma_dist(a: f64) -> Gamma {
    Gamma::new(a, 1.0).expect("valid parameters")
}

/// Chi-squared with `df = 2a` degrees of freedom, checked on the gamma
/// datasets at 2x (doubling is exact on these grids).
fn chi_squared(a: f64) -> ChiSquared {
    ChiSquared::new(2.0 * a).expect("valid parameters")
}

/// The Erlang distribution with shape `a` (a whole number) and rate 1.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "`a` is a whole number from 1 to 1e6 (`integer_shapes`)"
)]
fn erlang(a: f64) -> Erlang {
    Erlang::new(a as u64, 1.0).expect("valid parameters")
}

/// The inverse gamma distribution with shape `a` and rate 1.
fn inverse_gamma(a: f64) -> InverseGamma {
    InverseGamma::new(a, 1.0).expect("valid parameters")
}

/// The chi distribution with `k` degrees of freedom (an integer in the data).
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "`k` is a whole number from 1 to 1e4 in the data"
)]
fn chi(k: f64) -> Chi {
    assert!(
        k.fract() == 0.0 && k >= 1.0,
        "chi data has a non-integer k: {k}"
    );
    Chi::new(k as u64).expect("valid parameters")
}

/// The Poisson distribution with rate `lambda`.
fn poisson(lambda: f64) -> Poisson {
    Poisson::new(lambda).expect("valid parameters")
}

/// A count `k` of the data as statrs's `u64`. The data holds whole numbers up
/// to 1e18, all exact as doubles and below `u64::MAX`.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "checked: a whole number from 0 to 1e18"
)]
fn count(k: f64) -> u64 {
    assert!(
        k.fract() == 0.0 && (0.0..=1e18).contains(&k),
        "count data has a value that is not a whole number up to 1e18: {k}"
    );
    k as u64
}

/// Student's t with `df` degrees of freedom (the reference data has location
/// 0, scale 1).
fn students_t(df: f64) -> StudentsT {
    StudentsT::new(0.0, 1.0, df).expect("valid parameters")
}

/// The beta distribution with shapes `a` and `b`.
fn beta_dist(a: f64, b: f64) -> Beta {
    Beta::new(a, b).expect("valid parameters")
}

/// The F distribution with `d1` and `d2` degrees of freedom.
fn fisher_snedecor(d1: f64, d2: f64) -> FisherSnedecor {
    FisherSnedecor::new(d1, d2).expect("valid parameters")
}

/// The binomial distribution with `n` trials (a count of the data) and
/// success probability `p`.
fn binomial(n: f64, p: f64) -> Binomial {
    Binomial::new(p, count(n)).expect("valid parameters")
}

/// The negative binomial distribution (failures before the `r`-th success)
/// with success probability `p`.
fn negative_binomial(r: f64, p: f64) -> NegativeBinomial {
    NegativeBinomial::new(r, p).expect("valid parameters")
}

/// The points of a gamma dataset whose shape `a` is a whole number, the shapes
/// an Erlang distribution can have. The report counts only these points, and
/// its grid line says so.
fn integer_shapes(name: &str) -> Dataset {
    let mut data = Dataset::load(&workspace_root(), name).unwrap_or_else(|e| panic!("{name}: {e}"));
    data.points.retain(|p| p.scalar("a").fract() == 0.0);
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the whole-number shapes of the {name} grid (a = 1, 2, 3, 5, 10, 20, 50, 100, 1e3, \
         1e4, 1e5, 1e6), {} of its points. The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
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
        Check {
            function: "statrs_fix::function::gamma::gamma_lr",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::gamma_lr(p.scalar("a"), p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::gamma_lr",
            dataset: "gammainc_large",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::gamma_lr(p.scalar("a"), p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::checked_gamma_lr",
            dataset: "gammainc",
            expected: &[],
        }
        .run(|p| {
            dog.time(
                || match gamma::checked_gamma_lr(p.scalar("a"), p.scalar("x")) {
                    Ok(v) => Outcome::scalar(v),
                    Err(e) => Outcome::Error(format!("{e:?}")),
                },
            )
        }),
        // Q(a, x) is the gamma distribution's sf with rate 1, the gamma_sf
        // data's parametrisation.
        Check {
            function: "statrs_fix::function::gamma::gamma_ur",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma::gamma_ur(p.scalar("a"), p.scalar("x"))))),
        Check {
            function: "statrs_fix::function::gamma::checked_gamma_ur",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(
                || match gamma::checked_gamma_ur(p.scalar("a"), p.scalar("x")) {
                    Ok(v) => Outcome::scalar(v),
                    Err(e) => Outcome::Error(format!("{e:?}")),
                },
            )
        }),
        Check {
            function: "statrs_fix::distribution::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma_dist(p.scalar("a")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Gamma::sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(gamma_dist(p.scalar("a")).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::ChiSquared::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi_squared(p.scalar("a")).cdf(2.0 * p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::ChiSquared::sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi_squared(p.scalar("a")).sf(2.0 * p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Erlang::cdf",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run_on(integer_shapes("gamma_cdf"), |p| {
            dog.time(|| Outcome::scalar(erlang(p.scalar("a")).cdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::Erlang::sf",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run_on(integer_shapes("gamma_sf"), |p| {
            dog.time(|| Outcome::scalar(erlang(p.scalar("a")).sf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::InverseGamma::cdf",
            dataset: "invgamma_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(inverse_gamma(p.scalar("a")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::InverseGamma::sf",
            dataset: "invgamma_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(inverse_gamma(p.scalar("a")).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Chi::cdf",
            dataset: "chi_cdf",
            // `x * x / 2` still under- and overflows (finding 035); with
            // `gamma_lr` accepting 0 and +inf, only these 3 of its 54 points
            // still fail.
            expected: &[Expected {
                finding: "035-statrs-chi-cdf",
                points: expected::CHI_CDF_SQUARE,
            }],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi(p.scalar("k")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::Chi::sf",
            dataset: "chi_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(chi(p.scalar("k")).sf(p.scalar("x"))))),
        // `freedom` has no data of its own: the degrees of freedom `sf` reads
        // must be the data's k.
        Check {
            function: "statrs_fix::distribution::Chi::freedom",
            dataset: "chi_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let c = chi(p.scalar("k"));
                assert_eq!(
                    f64::from(u32::try_from(c.freedom()).unwrap()).to_bits(),
                    p.scalar("k").to_bits()
                );
                Outcome::scalar(c.sf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Poisson::cdf",
            dataset: "poisson_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(poisson(p.scalar("lambda")).cdf(count(p.scalar("k")))))
        }),
        Check {
            function: "statrs_fix::distribution::Poisson::sf",
            dataset: "poisson_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(poisson(p.scalar("lambda")).sf(count(p.scalar("k")))))
        }),
        Check {
            function: "statrs_fix::function::beta::beta_reg",
            dataset: "betainc",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::function::beta::beta_reg",
            dataset: "betainc_large",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::function::beta::beta_reg",
            dataset: "betainc_switch",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(beta::beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::function::beta::checked_beta_reg",
            dataset: "betainc",
            expected: &[],
        }
        .run(|p| {
            dog.time(
                || match beta::checked_beta_reg(p.scalar("a"), p.scalar("b"), p.scalar("x")) {
                    Ok(v) => Outcome::scalar(v),
                    Err(e) => Outcome::Error(format!("{e:?}")),
                },
            )
        }),
        Check {
            function: "statrs_fix::distribution::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).cdf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::Beta::sf",
            dataset: "beta_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| Outcome::scalar(beta_dist(p.scalar("a"), p.scalar("b")).sf(p.scalar("x"))))
        }),
        Check {
            function: "statrs_fix::distribution::StudentsT::cdf",
            dataset: "t_cdf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(students_t(p.scalar("df")).cdf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::StudentsT::sf",
            dataset: "t_sf",
            expected: &[],
        }
        .run(|p| dog.time(|| Outcome::scalar(students_t(p.scalar("df")).sf(p.scalar("x"))))),
        Check {
            function: "statrs_fix::distribution::FisherSnedecor::cdf",
            dataset: "f_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(fisher_snedecor(p.scalar("d1"), p.scalar("d2")).cdf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::FisherSnedecor::sf",
            dataset: "f_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(fisher_snedecor(p.scalar("d1"), p.scalar("d2")).sf(p.scalar("x")))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Binomial::cdf",
            dataset: "binom_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).cdf(count(p.scalar("k"))))
            })
        }),
        Check {
            function: "statrs_fix::distribution::Binomial::sf",
            dataset: "binom_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                Outcome::scalar(binomial(p.scalar("n"), p.scalar("p")).sf(count(p.scalar("k"))))
            })
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::cdf",
            dataset: "nbinom_cdf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let k = count(p.scalar("k"));
                Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).cdf(k))
            })
        }),
        Check {
            function: "statrs_fix::distribution::NegativeBinomial::sf",
            dataset: "nbinom_sf",
            expected: &[],
        }
        .run(|p| {
            dog.time(|| {
                let k = count(p.scalar("k"));
                Outcome::scalar(negative_binomial(p.scalar("r"), p.scalar("p")).sf(k))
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
        3e-15, 1e-13, 1e-13, 1e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 2e-13, 1e-13,
        3e-13, 2e-13, 2e-13, 2e-13, 1e-13, 2e-13, 2e-13, 4e-13, 2e-14, 2e-13, 2e-13, 2e-13, 1e-13,
        1e-13, 2e-13, 4e-13, 3e-13, 2e-13, 3e-13, 3e-13,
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

    // The incomplete gamma functions: errors and NaN as before (x = 0 and
    // x = +inf, which statrs rejected, are checked in `gamma_lr_limits`).
    {
        use statrs::function::gamma as up_gamma;
        for (a, x) in [
            (0.0, 1.0),
            (-1.0, 1.0),
            (f64::INFINITY, 1.0),
            (f64::NEG_INFINITY, 1.0),
            (1.0, -1.0),
            (1.0, f64::NEG_INFINITY),
            (f64::NAN, 1.0),
            (1.0, f64::NAN),
            (f64::NAN, 0.0),
            (f64::NAN, f64::INFINITY),
            (0.0, f64::NAN),
            (f64::NAN, f64::NAN),
        ] {
            assert_eq!(
                gamma::checked_gamma_lr(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                up_gamma::checked_gamma_lr(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                "checked_gamma_lr({a}, {x})"
            );
            assert_eq!(
                gamma::checked_gamma_ur(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                up_gamma::checked_gamma_ur(a, x)
                    .map(f64::to_bits)
                    .map_err(|e| e.to_string()),
                "checked_gamma_ur({a}, {x})"
            );
        }
    }

    // The gamma family: parameter errors, the branches that do not call
    // `gamma_lr` or `gamma_ur`, other parameters, min and max.
    {
        use statrs::distribution::{
            Chi as UpChi, ChiSquared as UpChiSquared, Erlang as UpErlang, Gamma as UpGamma,
            InverseGamma as UpInverseGamma, Poisson as UpPoisson,
        };
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        for (a, b) in [
            (nan, 1.0),
            (1.0, nan),
            (0.0, 1.0),
            (1.0, -1.0),
            (inf, inf),
            (inf, 1.0),
        ] {
            assert_eq!(Gamma::new(a, b).err(), UpGamma::new(a, b).err());
            assert_eq!(
                InverseGamma::new(a, b).err(),
                UpInverseGamma::new(a, b).err()
            );
            assert_eq!(ChiSquared::new(a).err(), UpChiSquared::new(a).err());
            assert_eq!(Poisson::new(a).err(), UpPoisson::new(a).err());
        }
        assert_eq!(Erlang::new(0, 1.0).err(), UpErlang::new(0, 1.0).err());
        assert_eq!(Chi::new(0).err(), UpChi::new(0).err());

        let close = |got: f64, want: f64, what: &str| {
            assert!(
                same(got, want) || (got - want).abs() <= 1e-9 * want.abs(),
                "{what}: {got} != {want}"
            );
        };
        let xs = [-1.0, 0.0, 0.05, 0.5, 1.0, 2.5, 3.0, 7.0, 30.0, inf, nan];
        for (a, rate) in [(3.0, inf), (3.5, 2.0), (0.25, 0.5), (12.0, 3.0)] {
            let (fix, up) = (Gamma::new(a, rate).unwrap(), UpGamma::new(a, rate).unwrap());
            for x in xs {
                close(
                    fix.cdf(x),
                    up.cdf(x),
                    &format!("Gamma({a}, {rate}).cdf({x})"),
                );
                close(fix.sf(x), up.sf(x), &format!("Gamma({a}, {rate}).sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (a, rate) in [(2.5, 1.5), (0.5, 4.0)] {
            let (fix, up) = (
                InverseGamma::new(a, rate).unwrap(),
                UpInverseGamma::new(a, rate).unwrap(),
            );
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("InverseGamma.cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("InverseGamma.sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        let (fix, up) = (
            ChiSquared::new(7.0).unwrap(),
            UpChiSquared::new(7.0).unwrap(),
        );
        let (fix_e, up_e) = (Erlang::new(4, 0.5).unwrap(), UpErlang::new(4, 0.5).unwrap());
        let (fix_c, up_c) = (Chi::new(3).unwrap(), UpChi::new(3).unwrap());
        for x in xs {
            close(fix.cdf(x), up.cdf(x), &format!("ChiSquared.cdf({x})"));
            close(fix.sf(x), up.sf(x), &format!("ChiSquared.sf({x})"));
            close(fix_e.cdf(x), up_e.cdf(x), &format!("Erlang.cdf({x})"));
            close(fix_e.sf(x), up_e.sf(x), &format!("Erlang.sf({x})"));
            close(fix_c.cdf(x), up_c.cdf(x), &format!("Chi.cdf({x})"));
            close(fix_c.sf(x), up_c.sf(x), &format!("Chi.sf({x})"));
        }
        assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        assert!(same(fix_e.min(), up_e.min()) && same(fix_e.max(), up_e.max()));
        assert!(same(fix_c.min(), up_c.min()) && same(fix_c.max(), up_c.max()));
        let (fix, up) = (Poisson::new(4.2).unwrap(), UpPoisson::new(4.2).unwrap());
        for k in 0..20 {
            close(fix.cdf(k), up.cdf(k), &format!("Poisson.cdf({k})"));
            close(fix.sf(k), up.sf(k), &format!("Poisson.sf({k})"));
        }
        assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
    }

    // The incomplete beta function: errors as before, and NaN for a NaN or
    // infinite shape even at x = 0 and x = 1, as before.
    {
        use statrs::function::beta as up_beta;
        // Any NaN counts as the same NaN.
        let bits = |v: f64| if v.is_nan() { 0 } else { v.to_bits() };
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        for (a, b, x) in [
            (0.0, 1.0, 0.5),
            (-1.0, 1.0, 0.5),
            (f64::NEG_INFINITY, 1.0, 0.5),
            (1.0, 0.0, 0.5),
            (1.0, -2.0, 0.5),
            (1.0, 1.0, -0.5),
            (1.0, 1.0, 1.5),
            (1.0, 1.0, nan),
            (1.0, 1.0, inf),
            (0.0, -1.0, 2.0),
            (nan, 1.0, 0.5),
            (1.0, nan, 0.5),
            (nan, 1.0, 0.0),
            (1.0, nan, 1.0),
            (inf, 1.0, 0.5),
            (1.0, inf, 0.5),
            (inf, inf, 0.0),
            (inf, 2.0, 1.0),
            (2.0, 3.0, 0.0),
            (2.0, 3.0, 1.0),
        ] {
            assert_eq!(
                beta::checked_beta_reg(a, b, x)
                    .map(bits)
                    .map_err(|e| e.to_string()),
                up_beta::checked_beta_reg(a, b, x)
                    .map(bits)
                    .map_err(|e| e.to_string()),
                "checked_beta_reg({a}, {b}, {x})"
            );
        }
    }

    // The beta family: parameter errors, the branches that do not call
    // `beta_reg`, other parameters where statrs is accurate, min and max.
    {
        use statrs::distribution::{
            Beta as UpBeta, Binomial as UpBinomial, FisherSnedecor as UpFisherSnedecor,
            NegativeBinomial as UpNegativeBinomial, StudentsT as UpStudentsT,
        };
        let nan = f64::NAN;
        let inf = f64::INFINITY;
        for (a, b) in [
            (nan, 1.0),
            (1.0, nan),
            (0.0, 1.0),
            (1.0, -1.0),
            (inf, 1.0),
            (1.0, inf),
            (-1.0, 0.0),
        ] {
            assert_eq!(Beta::new(a, b).err(), UpBeta::new(a, b).err());
            assert_eq!(
                FisherSnedecor::new(a, b).err(),
                UpFisherSnedecor::new(a, b).err()
            );
            assert_eq!(
                StudentsT::new(0.0, a, b).err(),
                UpStudentsT::new(0.0, a, b).err()
            );
            assert_eq!(
                StudentsT::new(a, 1.0, b).err(),
                UpStudentsT::new(a, 1.0, b).err()
            );
            assert_eq!(
                NegativeBinomial::new(a, b).err(),
                UpNegativeBinomial::new(a, b).err()
            );
            assert_eq!(Binomial::new(b, 5).err(), UpBinomial::new(b, 5).err());
        }
        for p in [-0.5, 1.5, 0.0, 1.0] {
            assert_eq!(Binomial::new(p, 5).err(), UpBinomial::new(p, 5).err());
            assert_eq!(
                NegativeBinomial::new(2.0, p).err(),
                UpNegativeBinomial::new(2.0, p).err()
            );
        }

        let close = |got: f64, want: f64, what: &str| {
            assert!(
                same(got, want) || (got - want).abs() <= 1e-9 * want.abs(),
                "{what}: {got} != {want}"
            );
        };
        let xs = [
            -1.0,
            0.0,
            0.1,
            0.5,
            0.9,
            1.0,
            2.5,
            7.0,
            inf,
            f64::NEG_INFINITY,
        ];
        for (a, b) in [(1.0, 1.0), (2.5, 3.0), (0.5, 0.5), (5.0, 1.5)] {
            let (fix, up) = (Beta::new(a, b).unwrap(), UpBeta::new(a, b).unwrap());
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("Beta({a}, {b}).cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("Beta({a}, {b}).sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (loc, scale, df) in [(0.0, 1.0, 3.0), (1.5, 2.0, 7.5), (0.0, 1.0, inf)] {
            let (fix, up) = (
                StudentsT::new(loc, scale, df).unwrap(),
                UpStudentsT::new(loc, scale, df).unwrap(),
            );
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("StudentsT.cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("StudentsT.sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (d1, d2) in [(3.0, 7.0), (10.0, 2.5)] {
            let (fix, up) = (
                FisherSnedecor::new(d1, d2).unwrap(),
                UpFisherSnedecor::new(d1, d2).unwrap(),
            );
            for x in xs {
                close(fix.cdf(x), up.cdf(x), &format!("FisherSnedecor.cdf({x})"));
                close(fix.sf(x), up.sf(x), &format!("FisherSnedecor.sf({x})"));
            }
            assert!(same(fix.min(), up.min()) && same(fix.max(), up.max()));
        }
        for (p, n) in [(0.3, 10), (0.0, 4), (1.0, 4), (0.5, 0)] {
            let (fix, up) = (Binomial::new(p, n).unwrap(), UpBinomial::new(p, n).unwrap());
            for k in 0..12 {
                close(
                    fix.cdf(k),
                    up.cdf(k),
                    &format!("Binomial({p}, {n}).cdf({k})"),
                );
                close(fix.sf(k), up.sf(k), &format!("Binomial({p}, {n}).sf({k})"));
            }
            assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
        }
        for (r, p) in [(3.0, 0.4), (0.5, 0.5), (2.5, 1.0)] {
            let (fix, up) = (
                NegativeBinomial::new(r, p).unwrap(),
                UpNegativeBinomial::new(r, p).unwrap(),
            );
            for k in 0..12 {
                close(
                    fix.cdf(k),
                    up.cdf(k),
                    &format!("NegativeBinomial({r}, {p}).cdf({k})"),
                );
                close(
                    fix.sf(k),
                    up.sf(k),
                    &format!("NegativeBinomial({r}, {p}).sf({k})"),
                );
            }
            assert_eq!((fix.min(), fix.max()), (up.min(), up.max()));
        }
    }
}

/// `beta_reg` near the ends and for shapes that statrs could not take:
/// no exact 1 within 1e-15 of x = 1 (finding 019, cause 1), and the
/// closed forms for b = 1 and a = 1 at shapes far beyond the data, where
/// statrs returned 0 and 1. The true values are from mpmath at 50 digits.
#[test]
fn beta_reg_limits() {
    for (a, b, x, want) in [
        // a = 1e4, b = 0.1, x = 1 - 1e-15 (the double 0.999999999999999).
        (1e4, 0.1, 0.999999999999999, 0.9165122714031607),
        (0.5, 0.5, 0.999999999999999, 0.9999999798763621),
        // I_x(a, 1) = x^a and I_x(1, b) = 1 - (1 - x)^b, where statrs's
        // prefactor gave 0 and 1.
        (3e16, 1.0, 0.9999999999999999, 0.03576916484591414),
        (1.0, 2e16, 1e-16, 0.8646647167633873),
    ] {
        let got = beta::beta_reg(a, b, x);
        assert!(
            (got - want).abs() <= 2e-15 * want.abs(),
            "beta_reg({a}, {b}, {x}) = {got}, want {want}"
        );
    }
    // I_0(a, b) = 0 and I_1(a, b) = 1 exactly, also for shapes so small or
    // large that the general formulas lose them (a = 5e-324, b = 2.5 gives
    // 1 at x = 0 there, and b = 1e300 gives NaN at x = 1).
    for (a, b) in [(2.5, 3.5), (5e-324, 2.5), (1e-300, 1e300), (1e300, 0.5)] {
        assert_eq!(
            beta::beta_reg(a, b, 0.0).to_bits(),
            0f64.to_bits(),
            "I_0({a}, {b})"
        );
        assert_eq!(
            beta::beta_reg(a, b, 1.0).to_bits(),
            1f64.to_bits(),
            "I_1({a}, {b})"
        );
    }
}

/// `NegativeBinomial` cdf and sf where k + 1 is not an f64 (above 2^53) and
/// p = 1/2, so that a change of 1 in k moves them by about 1e-8 relative:
/// the pair is moved from the nearest f64 to the exact k + 1, for steps of
/// -128 to 128 (`beta_reg_xy_whole_b`). At p = 1 every count gives cdf 1
/// and sf 0. The true values are from mpmath at 50 digits by the
/// reference's `nbinom_cdf` and `nbinom_sf` routes.
#[test]
fn negative_binomial_counts_above_2_53() {
    for (r, p, k, cdf, sf) in [
        (
            1e16,
            0.5,
            9_999_999_575_735_932,
            0.001349897944257788,
            0.9986501020557422,
        ), // k + 1 - nearest f64 = 1
        (
            1e16,
            0.5,
            9_999_999_575_735_934,
            0.0013498980069335882,
            0.9986501019930664,
        ), // k + 1 - nearest f64 = -1
        (
            1e16,
            0.5,
            10_000_000_424_264_068,
            0.9986501018363769,
            0.0013498981636230949,
        ), // k + 1 - nearest f64 = 1
        (
            1e16,
            0.5,
            10_000_000_424_264_070,
            0.9986501018990527,
            0.0013498981009472907,
        ), // k + 1 - nearest f64 = -1
        (
            2e16,
            0.5,
            19_999_999_400_000_001,
            0.0013498979762319896,
            0.998650102023768,
        ), // k + 1 - nearest f64 = 2
        (
            2e16,
            0.5,
            19_999_999_400_000_005,
            0.0013498980648689585,
            0.998650101935131,
        ), // k + 1 - nearest f64 = -2
        (
            2e16,
            0.5,
            19_999_999_400_000_000,
            0.0013498979540727482,
            0.9986501020459273,
        ), // k + 1 - nearest f64 = 1
        (
            2e16,
            0.5,
            19_999_999_400_000_002,
            0.0013498979983912313,
            0.9986501020016088,
        ), // k + 1 - nearest f64 = -1
        (
            2e16,
            0.5,
            20_000_000_600_000_001,
            0.9986501019129718,
            0.0013498980870282,
        ), // k + 1 - nearest f64 = 2
        (
            2e16,
            0.5,
            20_000_000_600_000_005,
            0.9986501020016088,
            0.0013498979983912324,
        ), // k + 1 - nearest f64 = -2
        (
            2e16,
            0.5,
            20_000_000_600_000_000,
            0.9986501018908126,
            0.0013498981091874427,
        ), // k + 1 - nearest f64 = 1
        (
            2e16,
            0.5,
            20_000_000_600_000_002,
            0.998650101935131,
            0.0013498980648689574,
        ), // k + 1 - nearest f64 = -1
        (
            2e18,
            0.5,
            1_999_999_994_000_000_127,
            0.0013498983052967596,
            0.9986501016947033,
        ), // k + 1 - nearest f64 = 128
        (
            2e18,
            0.5,
            1_999_999_994_000_000_383,
            0.0013498988725735713,
            0.9986501011274265,
        ), // k + 1 - nearest f64 = -128
        (
            2e18,
            0.5,
            1_999_999_994_000_000_000,
            0.0013498980238743597,
            0.9986501019761257,
        ), // k + 1 - nearest f64 = 1
        (
            2e18,
            0.5,
            1_999_999_994_000_000_254,
            0.0013498985867192131,
            0.9986501014132808,
        ), // k + 1 - nearest f64 = -1
        (
            2e18,
            0.5,
            1_999_999_994_000_000_001,
            0.001349898026090284,
            0.9986501019739097,
        ), // k + 1 - nearest f64 = 2
        (
            2e18,
            0.5,
            1_999_999_994_000_000_253,
            0.0013498985845032882,
            0.9986501014154967,
        ), // k + 1 - nearest f64 = -2
        (
            2e18,
            0.5,
            2_000_000_006_000_000_127,
            0.9986501022420365,
            0.001349897757963481,
        ), // k + 1 - nearest f64 = 128
        (
            2e18,
            0.5,
            2_000_000_006_000_000_383,
            0.9986501028093129,
            0.001349897190687099,
        ), // k + 1 - nearest f64 = -128
        (
            2e18,
            0.5,
            2_000_000_006_000_000_000,
            0.9986501019606142,
            0.0013498980393858292,
        ), // k + 1 - nearest f64 = 1
        (
            2e18,
            0.5,
            2_000_000_006_000_000_254,
            0.9986501025234588,
            0.0013498974765411861,
        ), // k + 1 - nearest f64 = -1
        (
            2e18,
            0.5,
            2_000_000_006_000_000_001,
            0.9986501019628301,
            0.001349898037169905,
        ), // k + 1 - nearest f64 = 2
        (
            2e18,
            0.5,
            2_000_000_006_000_000_253,
            0.9986501025212429,
            0.0013498974787571093,
        ), // k + 1 - nearest f64 = -2
    ] {
        let d = negative_binomial(r, p);
        for (got, want) in [(d.cdf(k), cdf), (d.sf(k), sf)] {
            assert!(
                (got - want).abs() <= 1e-14 * want,
                "NegativeBinomial({r}, {p}) at {k}: {got}, want {want}"
            );
        }
    }
    for k in [9_007_199_254_740_994, 18_014_398_509_481_985, u64::MAX - 1] {
        let d = negative_binomial(1e6, 1.0);
        assert_eq!((d.cdf(k), d.sf(k)), (1.0, 0.0), "p = 1 at {k}");
    }
}

/// Branches of patch 0004 that the datasets do not reach: the first term of
/// DLMF 8.17.8 far in the t and F tails (`beta_reg_small_x`, with its power
/// formed directly and, below the smallest normal double, in logarithms),
/// the callers' arguments where `df + x^2` or `d1 x + d2` overflows, and the
/// rounding error of `a + b` in `d` (`beta_power_exponent`), which moves
/// `I_x(a, b)` by about 1e-11 relative here. The true values are from mpmath
/// at 250 digits (the reference's `t_cdf`, `f_cdf`, `f_sf`, `beta_cdf` and
/// `beta_sf` routes; at 50 or 60 digits, a + b = 1e140 + 1/2 rounds to b and
/// B(1/2, 1e140) comes out as Gamma(1/2)).
#[test]
fn beta_callers_far_tails_and_rounding() {
    let (a, b) = (50000000.0137, 49999999.9929);
    // Tolerance 1e-14, but 1e-13 where the power is formed in logarithms
    // (5e-14 measured: the logarithm of the subnormal base is about -709).
    for (got, want, what) in [
        (
            students_t(1.0).cdf(-1e300),
            3.1830988618379065e-301,
            "t(1) cdf(-1e300)",
        ),
        // The point where the logarithm form would be furthest off (8e-14).
        (
            students_t(1.0).cdf(-6.531305526474689e269),
            4.873602756654386e-271,
            "t(1) cdf(-6.5e269)",
        ),
        (
            students_t(0.5).cdf(-1.79e308),
            2.39703163304366e-155,
            "t(0.5) cdf(-1.79e308)",
        ),
        (
            fisher_snedecor(0.5, 0.5).sf(1e10),
            0.0017055826816746616,
            "F(0.5, 0.5) sf(1e10)",
        ),
        // d1 x / (d1 x + d2) = 3e-314 would be subnormal (5e-10 apart).
        (
            fisher_snedecor(1.0, 2e140).cdf(6e-174),
            1.9544100476116797e-87,
            "F(1, 2e140) cdf(6e-174)",
        ),
        (
            fisher_snedecor(2.0, 3.0).cdf(1e-20),
            1e-20,
            "F(2, 3) cdf(1e-20)",
        ),
        (
            beta_dist(a, b).cdf(0.50025),
            0.999999713345782,
            "Beta cdf(0.50025)",
        ),
        (
            beta_dist(a, b).sf(0.50025),
            2.8665421800751466e-07,
            "Beta sf(0.50025)",
        ),
        (
            beta_dist(a, b).cdf(0.5001),
            0.9772497565637851,
            "Beta cdf(0.5001)",
        ),
        (
            beta_dist(a, b).sf(0.5001),
            0.02275024343621494,
            "Beta sf(0.5001)",
        ),
    ] {
        let tol = if what.starts_with("t(0.5)") {
            1e-13
        } else {
            1e-14
        };
        assert!(
            (got - want).abs() <= tol * want,
            "{what} = {got}, want {want}"
        );
    }
    // Overflowing df + x^2 or d1 x + d2 (with shapes below 1.3e154, where
    // beta_reg is finite): the tails are 0 and 1 to the last bit.
    let t = students_t(1e150);
    for x in [1.5e154, 1e300] {
        assert_eq!(
            (t.cdf(-x), t.sf(-x), t.cdf(x), t.sf(x)),
            (0.0, 1.0, 1.0, 0.0),
            "t(1e150) at {x}"
        );
    }
    for (d1, d2, x) in [
        (2.0, 1e150, 1e308),
        (1e150, 1e150, 1e160),
        (1e150, 3.0, 1e300),
        (1.5e154, 1.9e154, 1.2e154),
    ] {
        let f = fisher_snedecor(d1, d2);
        assert_eq!((f.cdf(x), f.sf(x)), (1.0, 0.0), "F({d1}, {d2}) at {x}");
    }
    // x out of [0, 1] while 1 - x rounds to 1.
    assert!(beta::checked_beta_reg(1.0, 1.0, -1e-300).is_err());
}

/// The limits that statrs rejected and the patch returns: P(a, 0) = 0,
/// Q(a, 0) = 1, P(a, +inf) = 1 and Q(a, +inf) = 0 (DLMF 8.2.1, 8.2.2).
#[test]
fn gamma_lr_limits() {
    for a in [1e-300, 0.01, 0.5, 1.0, 20.0, 1e6, 1e300] {
        assert_eq!(
            gamma::gamma_lr(a, 0.0).to_bits(),
            0f64.to_bits(),
            "P({a}, 0)"
        );
        assert_eq!(
            gamma::gamma_ur(a, 0.0).to_bits(),
            1f64.to_bits(),
            "Q({a}, 0)"
        );
        assert_eq!(
            gamma::gamma_lr(a, f64::INFINITY).to_bits(),
            1f64.to_bits(),
            "P({a}, inf)"
        );
        assert_eq!(
            gamma::gamma_ur(a, f64::INFINITY).to_bits(),
            0f64.to_bits(),
            "Q({a}, inf)"
        );
        assert_eq!(
            gamma::checked_gamma_lr(a, -0.0).map(f64::to_bits),
            Ok(0f64.to_bits())
        );
    }
}
