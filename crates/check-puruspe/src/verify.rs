use harness::{Check, Dataset, Expected, Outcome, Point, finish, workspace_root};

use crate::expected;

/// The points of the gammaln dataset where Gamma(x) is positive or x is a pole.
/// puruspe documents `ln_gamma` as the logarithm of Gamma, not of |Gamma|, so
/// where Gamma(x) < 0 (x < 0 with an odd floor) any answer but a value of
/// ln|Gamma| is outside its contract and those points are not run. The
/// report counts only these points, and its grid line says so.
fn gamma_not_negative() -> Dataset {
    let mut data =
        Dataset::load(&workspace_root(), "gammaln").unwrap_or_else(|e| panic!("gammaln: {e}"));
    data.points.retain(|p| {
        let x = p.scalar("x");
        x > 0.0 || p.tags.contains(&harness::Tag::Pole) || x.floor().rem_euclid(2.0) == 0.0
    });
    data.header.points = data.points.len();
    data.header.grid = format!(
        "the points of the gammaln grid where Gamma(x) > 0 or x is a pole, {} of its points \
         (puruspe's ln_gamma is the logarithm of Gamma, not of |Gamma|). The full grid: {}",
        data.points.len(),
        data.header.grid
    );
    data
}

/// `inverfc` on the normal quantile data, through Phi^-1(p) = -sqrt(2)
/// erfc^-1(2p) (DLMF 7.17.2 with Phi(x) = erfc(-x / sqrt 2) / 2, DLMF 7.18).
/// puruspe has no normal quantile; this is how its users get one. 2p is
/// exact (p <= 1), so `inverfc` sees an exact input, and the product with
/// the rounded sqrt(2) adds at most about 2.2e-16 relative error, far below
/// the 1e-13 tolerance.
fn inverfc_norm_ppf(p: &Point) -> Outcome {
    Outcome::scalar(-std::f64::consts::SQRT_2 * puruspe::inverfc(2.0 * p.scalar("p")))
}

/// `Y_n` through the integer-order function (the data has integer orders only).
fn yn(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::Yn(p.scalar("nu") as u32, p.scalar("x")))
}

/// `Y_nu` through the real-order function, which also returns `J_nu`.
fn ynu(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::Jnu_Ynu(p.scalar("nu"), p.scalar("x")).1)
}

/// `J_n` through the integer-order function.
fn jn(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::Jn(p.scalar("nu") as u32, p.scalar("x")))
}

/// `J_nu` through the real-order function, which also returns `Y_nu`.
fn jnu(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::Jnu_Ynu(p.scalar("nu"), p.scalar("x")).0)
}

/// `I_n` through the integer-order function.
fn in_(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::In(p.scalar("nu") as u32, p.scalar("x")))
}

/// `I_nu` through the real-order function, which also returns `K_nu`.
fn inu(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::Inu_Knu(p.scalar("nu"), p.scalar("x")).0)
}

/// `K_n` through the integer-order function.
fn kn(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::Kn(p.scalar("nu") as u32, p.scalar("x")))
}

/// `K_nu` through the real-order function, which also returns `I_nu`.
fn knu(p: &Point) -> Outcome {
    Outcome::scalar(puruspe::Inu_Knu(p.scalar("nu"), p.scalar("x")).1)
}

#[test]
fn puruspe_matches_reference() {
    let results = [
        Check {
            function: "puruspe::erfcx",
            dataset: "erfcx",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::erfcx(p.scalar("x")))),
        Check {
            function: "puruspe::erf",
            dataset: "erf",
            expected: &[Expected {
                finding: "058-puruspe-erf",
                points: expected::ERF,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::erf(p.scalar("x")))),
        Check {
            function: "puruspe::dawson",
            dataset: "dawson",
            expected: &[Expected {
                finding: "061-puruspe-dawson",
                points: expected::DAWSON,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::dawson(p.scalar("x")))),
        Check {
            function: "puruspe::faddeeva",
            dataset: "faddeeva",
            expected: &[
                Expected {
                    finding: "062-puruspe-faddeeva",
                    points: expected::FADDEEVA,
                },
                Expected {
                    finding: "061-puruspe-dawson",
                    points: expected::FADDEEVA_DAWSON,
                },
            ],
        }
        .run(|p| {
            let (re, im) = puruspe::faddeeva(p.scalar("x"), p.scalar("y"));
            Outcome::Value(vec![vec![re], vec![im]])
        }),
        Check {
            function: "puruspe::lambert_w0",
            dataset: "lambertw0",
            expected: &[Expected {
                finding: "063-puruspe-lambert_w0",
                points: expected::LAMBERT_W0,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::lambert_w0(p.scalar("x")))),
        Check {
            function: "puruspe::sp_lambert_w0",
            dataset: "lambertw0",
            expected: &[Expected {
                finding: "063-puruspe-lambert_w0",
                points: expected::SP_LAMBERT_W0,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::sp_lambert_w0(p.scalar("x")))),
        Check {
            function: "puruspe::lambert_wm1",
            dataset: "lambertwm1",
            expected: &[Expected {
                finding: "063-puruspe-lambert_w0",
                points: expected::LAMBERT_WM1,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::lambert_wm1(p.scalar("x")))),
        Check {
            function: "puruspe::sp_lambert_wm1",
            dataset: "lambertwm1",
            expected: &[Expected {
                finding: "063-puruspe-lambert_w0",
                points: expected::SP_LAMBERT_WM1,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::sp_lambert_wm1(p.scalar("x")))),
        Check {
            function: "puruspe::lambert_w",
            dataset: "lambertw",
            expected: &[Expected {
                finding: "064-puruspe-lambert_w",
                points: expected::LAMBERT_W,
            }],
        }
        .run(|p| {
            let (re, im) = puruspe::lambert_w(p.scalar("k") as i32, p.scalar("x"), p.scalar("y"));
            Outcome::Value(vec![vec![re], vec![im]])
        }),
        Check {
            function: "puruspe::lambert_w",
            dataset: "lambertw_near",
            expected: &[Expected {
                finding: "263-puruspe-lambert_w-branches",
                points: expected::LAMBERT_W_NEAR,
            }],
        }
        .run(|p| {
            let (re, im) = puruspe::lambert_w(p.scalar("k") as i32, p.scalar("x"), p.scalar("y"));
            Outcome::Value(vec![vec![re, im]])
        }),
        Check {
            function: "puruspe::faddeeva",
            dataset: "faddeeva_lower",
            expected: &[
                Expected {
                    finding: "062-puruspe-faddeeva",
                    points: expected::FADDEEVA_LOWER,
                },
                Expected {
                    finding: "061-puruspe-dawson",
                    points: expected::FADDEEVA_LOWER_DAWSON,
                },
            ],
        }
        .run(|p| {
            let (re, im) = puruspe::faddeeva(p.scalar("x"), p.scalar("y"));
            Outcome::Value(vec![vec![re, im]])
        }),
        Check {
            function: "puruspe::erfc",
            dataset: "erfc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::erfc(p.scalar("x")))),
        Check {
            function: "puruspe::inverfc",
            dataset: "norm_ppf",
            expected: &[Expected {
                finding: "058-puruspe-erf",
                points: expected::INVERFC,
            }],
        }
        .run(inverfc_norm_ppf),
        Check {
            function: "puruspe::inverf",
            dataset: "erfinv",
            expected: &[
                Expected {
                    finding: "059-puruspe-inverf",
                    points: expected::INVERF,
                },
                Expected {
                    finding: "059-puruspe-inverf",
                    points: expected::INVERF_INVERFC,
                },
            ],
        }
        .run(|p| Outcome::scalar(puruspe::inverf(p.scalar("p")))),
        Check {
            function: "puruspe::gammp",
            dataset: "gammainc",
            expected: &[Expected {
                finding: "002-puruspe-gammp",
                points: expected::GAMMP,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::gammp(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "puruspe::gammp",
            dataset: "gammainc_large",
            expected: &[Expected {
                finding: "002-puruspe-gammp",
                points: expected::GAMMP_LARGE,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::gammp(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "puruspe::gammp",
            dataset: "gamma_cdf",
            expected: &[
                Expected {
                    finding: "002-puruspe-gammp",
                    points: expected::GAMMP_CDF,
                },
                Expected {
                    finding: "034-puruspe-gammq",
                    points: expected::GAMMP_CDF_TINY_X,
                },
            ],
        }
        .run(|p| Outcome::scalar(puruspe::gammp(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "puruspe::gammq",
            dataset: "gamma_sf",
            expected: &[
                Expected {
                    finding: "002-puruspe-gammp",
                    points: expected::GAMMQ_APPROX,
                },
                Expected {
                    finding: "034-puruspe-gammq",
                    points: expected::GAMMQ,
                },
            ],
        }
        .run(|p| Outcome::scalar(puruspe::gammq(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "puruspe::invgammp",
            dataset: "gamma_ppf",
            expected: &[
                Expected {
                    finding: "056-puruspe-invgammp",
                    points: expected::INVGAMMP,
                },
                Expected {
                    finding: "056-puruspe-invgammp",
                    points: expected::INVGAMMP_GAMMP,
                },
            ],
        }
        .run(|p| Outcome::scalar(puruspe::invgammp(p.scalar("p"), p.scalar("a")))),
        Check {
            function: "puruspe::invbetai",
            dataset: "betaincinv",
            expected: &[
                Expected {
                    finding: "057-puruspe-invbetai",
                    points: expected::INVBETAI,
                },
                Expected {
                    finding: "057-puruspe-invbetai",
                    points: expected::INVBETAI_BETAI,
                },
            ],
        }
        .run(|p| {
            Outcome::scalar(puruspe::invbetai(
                p.scalar("p"),
                p.scalar("a"),
                p.scalar("b"),
            ))
        }),
        Check {
            function: "puruspe::beta",
            dataset: "beta",
            expected: &[
                Expected {
                    finding: "060-puruspe-beta",
                    points: expected::BETA,
                },
                Expected {
                    finding: "033-puruspe-ln-gamma",
                    points: expected::BETA_LN_GAMMA,
                },
            ],
        }
        .run(|p| Outcome::scalar(puruspe::beta(p.scalar("a"), p.scalar("b")))),
        Check {
            function: "puruspe::gamma",
            dataset: "gamma",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::gamma(p.scalar("x")))),
        Check {
            function: "puruspe::ln_gamma",
            dataset: "gammaln",
            expected: &[Expected {
                finding: "033-puruspe-ln-gamma",
                points: expected::LN_GAMMA,
            }],
        }
        .run_on(gamma_not_negative(), |p| {
            Outcome::scalar(puruspe::ln_gamma(p.scalar("x")))
        }),
        Check {
            function: "puruspe::betai",
            dataset: "betainc",
            expected: &[Expected {
                finding: "001-puruspe-betai",
                points: expected::BETAI,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::betai(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "puruspe::betai",
            dataset: "betainc_large",
            expected: &[Expected {
                finding: "001-puruspe-betai",
                points: expected::BETAI_LARGE,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::betai(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "puruspe::betai",
            dataset: "betainc_switch",
            expected: &[Expected {
                finding: "001-puruspe-betai",
                points: expected::BETAI_SWITCH,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::betai(p.scalar("a"), p.scalar("b"), p.scalar("x")))),
        Check {
            function: "puruspe::Kn",
            dataset: "kv",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::Kn(p.scalar("nu") as u32, p.scalar("x")))),
        Check {
            function: "puruspe::Yn",
            dataset: "yv",
            expected: &[],
        }
        .run(yn),
        Check {
            function: "puruspe::Yn",
            dataset: "yv_large",
            expected: &[],
        }
        .run(yn),
        Check {
            function: "puruspe::Jnu_Ynu",
            dataset: "yv",
            expected: &[],
        }
        .run(ynu),
        Check {
            function: "puruspe::Jnu_Ynu",
            dataset: "yv_large",
            expected: &[Expected {
                finding: "005-puruspe-jnu_ynu",
                points: expected::JNU_YNU_LARGE,
            }],
        }
        .run(ynu),
        Check {
            function: "puruspe::Jn",
            dataset: "jv",
            expected: &[Expected {
                finding: "006-puruspe-jn",
                points: expected::JN,
            }],
        }
        .run(jn),
        Check {
            function: "puruspe::Jn",
            dataset: "jv_large",
            expected: &[Expected {
                finding: "006-puruspe-jn",
                points: expected::JN_LARGE,
            }],
        }
        .run(jn),
        Check {
            function: "puruspe::Jn",
            dataset: "j0",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::Jn(0, p.scalar("x")))),
        Check {
            function: "puruspe::Jn",
            dataset: "j0_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::Jn(0, p.scalar("x")))),
        Check {
            function: "puruspe::Jn",
            dataset: "j1",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::Jn(1, p.scalar("x")))),
        Check {
            function: "puruspe::Jn",
            dataset: "j1_large",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::Jn(1, p.scalar("x")))),
        Check {
            function: "puruspe::Kn",
            dataset: "k0",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe::Kn(0, p.scalar("x")))),
        Check {
            function: "puruspe::Jnu_Ynu",
            dataset: "jv",
            expected: &[Expected {
                finding: "005-puruspe-jnu_ynu",
                points: expected::JNU_JV,
            }],
        }
        .run(jnu),
        Check {
            function: "puruspe::Jnu_Ynu",
            dataset: "jv_large",
            expected: &[Expected {
                finding: "005-puruspe-jnu_ynu",
                points: expected::JNU_JV_LARGE,
            }],
        }
        .run(jnu),
        Check {
            function: "puruspe::In",
            dataset: "iv",
            expected: &[Expected {
                finding: "007-puruspe-in",
                points: expected::IN,
            }],
        }
        .run(in_),
        Check {
            function: "puruspe::In",
            dataset: "iv_large",
            expected: &[Expected {
                finding: "007-puruspe-in",
                points: expected::IN_LARGE,
            }],
        }
        .run(in_),
        Check {
            function: "puruspe::Inu_Knu",
            dataset: "iv",
            expected: &[Expected {
                finding: "008-puruspe-inu_knu",
                points: expected::INU_IV,
            }],
        }
        .run(inu),
        Check {
            function: "puruspe::Inu_Knu",
            dataset: "iv_large",
            expected: &[Expected {
                finding: "008-puruspe-inu_knu",
                points: expected::INU_IV_LARGE,
            }],
        }
        .run(inu),
        Check {
            function: "puruspe::Inu_Knu",
            dataset: "iv_nonint",
            expected: &[Expected {
                finding: "008-puruspe-inu_knu",
                points: expected::INU_IV_NONINT,
            }],
        }
        .run(inu),
        Check {
            function: "puruspe::In",
            dataset: "iv_negative",
            expected: &[
                Expected {
                    finding: "007-puruspe-in",
                    points: expected::IN_NEGATIVE,
                },
                Expected {
                    finding: "338-puruspe-i1-negative",
                    points: expected::I1_NEGATIVE,
                },
            ],
        }
        .run(in_),
        Check {
            function: "puruspe::Kn",
            dataset: "kv_large",
            expected: &[Expected {
                finding: "337-puruspe-kn",
                points: expected::KN_LARGE,
            }],
        }
        .run(kn),
        Check {
            function: "puruspe::Inu_Knu",
            dataset: "kv",
            expected: &[],
        }
        .run(knu),
        Check {
            function: "puruspe::Inu_Knu",
            dataset: "kv_large",
            expected: &[Expected {
                finding: "337-puruspe-kn",
                points: expected::KNU_LARGE,
            }],
        }
        .run(knu),
        Check {
            function: "puruspe::utils::ldexp",
            dataset: "ldexp",
            expected: &[Expected {
                finding: "339-puruspe-ldexp",
                points: expected::LDEXP,
            }],
        }
        .run(|p| Outcome::scalar(puruspe::utils::ldexp(p.scalar("x"), p.scalar("e") as i32))),
        Check {
            function: "puruspe::utils::frexp",
            dataset: "frexp",
            expected: &[Expected {
                finding: "339-puruspe-ldexp",
                points: expected::FREXP,
            }],
        }
        .run(|p| {
            let (mantissa, exponent) = puruspe::utils::frexp(p.scalar("x"));
            Outcome::Value(vec![vec![mantissa], vec![f64::from(exponent)]])
        }),
    ];
    finish("puruspe", &results);
}

/// The fixes in `fixes/puruspe/`. Here the first patch: `betai`, `gammp`, `gammq`,
/// `erfc`, `invgammp` and `invbetai` on the same data as their puruspe
/// originals, and `ln_gamma` on the gammaln points where it is defined.
/// Every point passes, so no expected failures are listed. The bounds below
/// are the verified accuracy documented in `puruspe_fix`, per dataset (worst
/// errors 1.1e-13, 3.0e-13, 1.7e-14, 3.4e-16, 7.7e-14, 8.9e-14, 1.7e-13,
/// 1.6e-13, 7.7e-14, 6.6e-14 and 1.4e-13, rounded up). They sit 1 to 200
/// times below each dataset's tolerance, so they notice a loss of accuracy
/// that the tolerance would not: `betai_small_b` turned off (the continued
/// fraction: 2.1e-12 on `betainc`, 5.0e-11 on `betainc_switch`), for
/// `betainc_large` the continued fraction at the mean instead of the
/// quadrature (4.4e-13), for `gammq` the small-a series turned off
/// (2.3e-13), for
/// `erfc` the rounding of y^2 that `gamma_temme` corrects.
/// `docs/tolerance-proposal.md` compares them with the dataset tolerances
/// and proposes tighter tolerances for the owner to decide. The second patch's functions and bounds are in
/// `fix.rs`.
#[test]
fn puruspe_fix_matches_reference() {
    let betai = |p: &Point| {
        Outcome::scalar(puruspe_fix::betai(
            p.scalar("a"),
            p.scalar("b"),
            p.scalar("x"),
        ))
    };
    let gammp = |p: &Point| Outcome::scalar(puruspe_fix::gammp(p.scalar("a"), p.scalar("x")));
    let results = [
        Check {
            function: "puruspe_fix::betai",
            dataset: "betainc",
            expected: &[],
        }
        .run(betai),
        Check {
            function: "puruspe_fix::betai",
            dataset: "betainc_large",
            expected: &[],
        }
        .run(betai),
        Check {
            function: "puruspe_fix::betai",
            dataset: "betainc_switch",
            expected: &[],
        }
        .run(betai),
        Check {
            function: "puruspe_fix::ln_gamma",
            dataset: "gammaln",
            expected: &[],
        }
        .run_on(gamma_not_negative(), |p| {
            Outcome::scalar(puruspe_fix::ln_gamma(p.scalar("x")))
        }),
        Check {
            function: "puruspe_fix::gammp",
            dataset: "gammainc",
            expected: &[],
        }
        .run(gammp),
        Check {
            function: "puruspe_fix::gammp",
            dataset: "gammainc_large",
            expected: &[],
        }
        .run(gammp),
        Check {
            function: "puruspe_fix::gammp",
            dataset: "gamma_cdf",
            expected: &[],
        }
        .run(gammp),
        Check {
            function: "puruspe_fix::gammq",
            dataset: "gamma_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe_fix::gammq(p.scalar("a"), p.scalar("x")))),
        Check {
            function: "puruspe_fix::erfc",
            dataset: "erfc",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe_fix::erfc(p.scalar("x")))),
        Check {
            function: "puruspe_fix::invgammp",
            dataset: "gamma_ppf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(puruspe_fix::invgammp(p.scalar("p"), p.scalar("a")))),
        Check {
            function: "puruspe_fix::invbetai",
            dataset: "betaincinv",
            expected: &[],
        }
        .run(|p| {
            Outcome::scalar(puruspe_fix::invbetai(
                p.scalar("p"),
                p.scalar("a"),
                p.scalar("b"),
            ))
        }),
    ];
    let bounds = [
        2e-13, 4e-13, 2e-14, 1e-15, 8e-14, 1e-13, 2e-13, 2e-13, 8e-14, 7e-14, 2e-13,
    ];
    let (results, bounds): (Vec<_>, Vec<_>) = results
        .into_iter()
        .zip(bounds)
        .chain(crate::fix::second_patch())
        .unzip();
    finish("puruspe-fix", &results);
    for (result, bound) in results.iter().zip(bounds) {
        let worst = result.points.iter().map(|p| p.error).fold(0.0, f64::max);
        println!(
            "WORST {} {} {worst:e}",
            result.check.function, result.check.dataset
        );
        assert!(
            worst <= bound,
            "{} on {}: worst relative error {worst:e} > {bound:e}",
            result.check.function,
            result.check.dataset
        );
    }
}

/// Distance in units in the last place between two finite doubles, counting
/// across zero (the doubles in order, as integers).
fn ulps(a: f64, b: f64) -> u64 {
    let key = |v: f64| {
        let bits = v.to_bits() as i64;
        if bits < 0 { i64::MIN - bits } else { bits }
    };
    key(a).abs_diff(key(b))
}

/// The ulp-level accuracy of `puruspe_fix::ln_gamma` that its documentation
/// states, which the 1e-15 relative bound above is too coarse to hold: at
/// most 2 ulps from the correctly rounded mpmath value for 0.5 <= x < 1.5
/// (the zero at 1, where the result is formed from the small t = x - 1) and
/// at most 1 ulp everywhere else, and +inf at the poles and where the value
/// overflows. From x = 10 on the product that rounding would spoil is
/// recovered exactly, which gives the correctly rounded value at 647 of the
/// 714 points; without that all 714 stay within 1 ulp, but only 461 are
/// correctly rounded, so the test asks for 600.
#[test]
fn puruspe_fix_ln_gamma_within_ulps() {
    let mut correctly_rounded = 0;
    for p in gamma_not_negative().points {
        let x = p.scalar("x");
        let got = puruspe_fix::ln_gamma(x);
        if p.tags.contains(&harness::Tag::Pole) || p.tags.contains(&harness::Tag::Overflow) {
            assert!(got == f64::INFINITY, "ln_gamma({x:e}) = {got:e}, not +inf");
            continue;
        }
        let want = p.mpmath["y"][0];
        let limit = if (0.5..1.5).contains(&x) { 2 } else { 1 };
        let off = ulps(got, want);
        assert!(
            off <= limit,
            "ln_gamma({x:e}) = {got:e} is {off} ulps from {want:e}"
        );
        if x >= 10.0 && off == 0 {
            correctly_rounded += 1;
        }
    }
    assert!(
        correctly_rounded >= 600,
        "ln_gamma is correctly rounded at only {correctly_rounded} points from x = 10 on"
    );
}
