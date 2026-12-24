use cdflib::error::SearchError;
use cdflib::traits::{Continuous, ContinuousCdf, Discrete, DiscreteCdf};
use cdflib::{Beta, Binomial, BinomialError, ChiSquared, FisherSnedecor, Gamma, Normal, StudentsT};
use harness::{Check, Expected, Outcome, Point, finish};

use crate::expected;

/// The crate's value, or its error.
fn outcome<E: std::fmt::Display>(r: Result<f64, E>) -> Outcome {
    match r {
        Ok(v) => Outcome::scalar(v),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// A whole-number input as the crate's integer argument.
fn whole(p: &Point, name: &str) -> u64 {
    let v = p.scalar(name);
    assert!(
        v.fract() == 0.0 && (0.0..=1e15).contains(&v),
        "{name} = {v}"
    );
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "a whole number from 0 to 1e15 (asserted above)"
    )]
    let v = v as u64;
    v
}

fn binomial(p: &Point) -> Binomial {
    Binomial::new(whole(p, "n"), p.scalar("p"))
}

fn successes(p: &Point) -> u64 {
    whole(p, "k")
}

/// SciPy's `binom.isf`, the smallest whole k with S(k) <= q, from the crate's
/// inverse, the real s in [0, n] with S(s) = q on the continuous extension of
/// the survival function, as documented: S decreases, so k is s rounded up.
/// "Answer below 0" means S(0) < q already, so k = 0.
fn binomial_isf(p: &Point) -> Outcome {
    match binomial(p).inverse_ccdf(p.scalar("q")) {
        Err(BinomialError::Search(SearchError::AnswerBelowLowerBound { .. })) => {
            Outcome::scalar(0.0)
        }
        s => outcome(s.map(f64::ceil)),
    }
}

#[test]
fn cdflib_matches_reference() {
    let results = [
        Check {
            function: "cdflib::FisherSnedecor::inverse_ccdf",
            dataset: "f_isf",
            expected: &[
                Expected {
                    finding: "086-cdflib-fisher-snedecor-inverse-ccdf",
                    points: expected::F_TINY,
                },
                Expected {
                    finding: "086-cdflib-fisher-snedecor-inverse-ccdf",
                    points: expected::F_RANGE,
                },
                Expected {
                    finding: "086-cdflib-fisher-snedecor-inverse-ccdf",
                    points: expected::F_SEARCH,
                },
            ],
        }
        .run(|p| {
            let d = FisherSnedecor::new(p.scalar("d1"), p.scalar("d2"));
            outcome(d.inverse_ccdf(p.scalar("q")))
        }),
        Check {
            function: "cdflib::ChiSquared::inverse_ccdf",
            dataset: "chi2_isf",
            expected: &[
                Expected {
                    finding: "196-cdflib-chi-squared-inverse-ccdf",
                    points: expected::CHI2_TINY,
                },
                Expected {
                    finding: "196-cdflib-chi-squared-inverse-ccdf",
                    points: expected::CHI2_SEARCH,
                },
            ],
        }
        .run(|p| outcome(ChiSquared::new(p.scalar("df")).inverse_ccdf(p.scalar("q")))),
        Check {
            function: "cdflib::Beta::inverse_ccdf",
            dataset: "beta_isf",
            expected: &[
                Expected {
                    finding: "197-cdflib-beta-inverse-ccdf",
                    points: expected::BETA_ERROR,
                },
                Expected {
                    finding: "197-cdflib-beta-inverse-ccdf",
                    points: expected::BETA_SEARCH,
                },
            ],
        }
        .run(|p| outcome(Beta::new(p.scalar("a"), p.scalar("b")).inverse_ccdf(p.scalar("q")))),
        Check {
            function: "cdflib::Binomial::inverse_ccdf, rounded up",
            dataset: "binom_isf",
            expected: &[
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_START,
                },
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_NO_MASS,
                },
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_TINY,
                },
                Expected {
                    finding: "198-cdflib-binomial-inverse-ccdf",
                    points: expected::BINOM_SEARCH,
                },
            ],
        }
        .run(binomial_isf),
        Check {
            function: "cdflib::Gamma::inverse_ccdf",
            dataset: "gamma_isf",
            expected: &[
                Expected {
                    finding: "199-cdflib-gamma-inverse-ccdf",
                    points: expected::GAMMA_ERROR,
                },
                Expected {
                    finding: "199-cdflib-gamma-inverse-ccdf",
                    points: expected::GAMMA_DIGITS,
                },
            ],
        }
        .run(|p| outcome(Gamma::new(p.scalar("a"), 1.0).inverse_ccdf(p.scalar("q")))),
        // The distribution functions and densities (part 102).
        Check {
            function: "cdflib::Normal::cdf",
            dataset: "norm_cdf",
            expected: &[Expected {
                finding: "217-cdflib-cdf-zero",
                points: expected::NORMAL_CDF,
            }],
        }
        .run(|p| Outcome::scalar(Normal::new(0.0, 1.0).cdf(p.scalar("x")))),
        Check {
            function: "cdflib::StudentsT::cdf",
            dataset: "t_cdf",
            expected: &[Expected {
                finding: "215-cdflib-students-t-cdf-overflow",
                points: expected::T_CDF,
            }],
        }
        .run(|p| Outcome::scalar(StudentsT::new(p.scalar("df")).cdf(p.scalar("x")))),
        Check {
            function: "cdflib::Gamma::cdf",
            dataset: "gamma_cdf",
            expected: &[
                Expected {
                    finding: "217-cdflib-cdf-zero",
                    points: expected::GAMMA_CDF,
                },
                Expected {
                    finding: "216-cdflib-cdf-large-parameters",
                    points: expected::GAMMA_CDF_DIGITS,
                },
            ],
        }
        .run(|p| Outcome::scalar(Gamma::new(p.scalar("a"), 1.0).cdf(p.scalar("x")))),
        Check {
            function: "cdflib::ChiSquared::cdf (at 2a and 2x)",
            dataset: "gamma_cdf",
            expected: &[
                Expected {
                    finding: "217-cdflib-cdf-zero",
                    points: expected::GAMMA_CDF,
                },
                Expected {
                    finding: "216-cdflib-cdf-large-parameters",
                    points: expected::GAMMA_CDF_DIGITS,
                },
            ],
        }
        .run(|p| Outcome::scalar(ChiSquared::new(2.0 * p.scalar("a")).cdf(2.0 * p.scalar("x")))),
        Check {
            function: "cdflib::Beta::cdf",
            dataset: "beta_cdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Beta::new(p.scalar("a"), p.scalar("b")).cdf(p.scalar("x")))),
        Check {
            function: "cdflib::FisherSnedecor::cdf",
            dataset: "f_cdf",
            expected: &[],
        }
        .run(|p| {
            Outcome::scalar(FisherSnedecor::new(p.scalar("d1"), p.scalar("d2")).cdf(p.scalar("x")))
        }),
        Check {
            function: "cdflib::Binomial::cdf",
            dataset: "binom_cdf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::BINOM_CDF,
            }],
        }
        .run(|p| Outcome::scalar(binomial(p).cdf(successes(p)))),
        Check {
            function: "cdflib::Normal::ccdf",
            dataset: "norm_sf",
            expected: &[Expected {
                finding: "217-cdflib-cdf-zero",
                points: expected::NORMAL_CCDF,
            }],
        }
        .run(|p| Outcome::scalar(Normal::new(0.0, 1.0).ccdf(p.scalar("x")))),
        Check {
            function: "cdflib::StudentsT::ccdf",
            dataset: "t_sf",
            expected: &[Expected {
                finding: "215-cdflib-students-t-cdf-overflow",
                points: expected::T_CCDF,
            }],
        }
        .run(|p| Outcome::scalar(StudentsT::new(p.scalar("df")).ccdf(p.scalar("x")))),
        Check {
            function: "cdflib::Gamma::ccdf",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::GAMMA_CCDF_DIGITS,
            }],
        }
        .run(|p| Outcome::scalar(Gamma::new(p.scalar("a"), 1.0).ccdf(p.scalar("x")))),
        Check {
            function: "cdflib::ChiSquared::ccdf (at 2a and 2x)",
            dataset: "gamma_sf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::GAMMA_CCDF_DIGITS,
            }],
        }
        .run(|p| Outcome::scalar(ChiSquared::new(2.0 * p.scalar("a")).ccdf(2.0 * p.scalar("x")))),
        Check {
            function: "cdflib::Beta::ccdf",
            dataset: "beta_sf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Beta::new(p.scalar("a"), p.scalar("b")).ccdf(p.scalar("x")))),
        Check {
            function: "cdflib::FisherSnedecor::ccdf",
            dataset: "f_sf",
            expected: &[],
        }
        .run(|p| {
            Outcome::scalar(FisherSnedecor::new(p.scalar("d1"), p.scalar("d2")).ccdf(p.scalar("x")))
        }),
        Check {
            function: "cdflib::Binomial::ccdf",
            dataset: "binom_sf",
            expected: &[Expected {
                finding: "216-cdflib-cdf-large-parameters",
                points: expected::BINOM_CCDF,
            }],
        }
        .run(|p| Outcome::scalar(binomial(p).ccdf(successes(p)))),
        Check {
            function: "cdflib::Normal::pdf",
            dataset: "norm_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Normal::new(0.0, 1.0).pdf(p.scalar("x")))),
        Check {
            function: "cdflib::Normal::ln_pdf",
            dataset: "norm_logpdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(Normal::new(0.0, 1.0).ln_pdf(p.scalar("x")))),
        Check {
            function: "cdflib::StudentsT::pdf",
            dataset: "t_pdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(StudentsT::new(p.scalar("df")).pdf(p.scalar("x")))),
        Check {
            function: "cdflib::StudentsT::ln_pdf",
            dataset: "t_logpdf",
            expected: &[],
        }
        .run(|p| Outcome::scalar(StudentsT::new(p.scalar("df")).ln_pdf(p.scalar("x")))),
        Check {
            function: "cdflib::Gamma::pdf",
            dataset: "gamma_pdf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::GAMMA_PDF,
            }],
        }
        .run(|p| Outcome::scalar(Gamma::new(p.scalar("a"), 1.0).pdf(p.scalar("x")))),
        Check {
            function: "cdflib::ChiSquared::pdf",
            dataset: "chi2_pdf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::CHI2_PDF,
            }],
        }
        .run(|p| Outcome::scalar(ChiSquared::new(p.scalar("df")).pdf(p.scalar("x")))),
        Check {
            function: "cdflib::Beta::pdf",
            dataset: "beta_pdf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::BETA_PDF,
            }],
        }
        .run(|p| Outcome::scalar(Beta::new(p.scalar("a"), p.scalar("b")).pdf(p.scalar("x")))),
        Check {
            function: "cdflib::Binomial::pmf",
            dataset: "binom_pmf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::BINOM_PMF,
            }],
        }
        .run(|p| Outcome::scalar(binomial(p).pmf(successes(p)))),
        Check {
            function: "cdflib::Binomial::ln_pmf",
            dataset: "binom_logpmf",
            expected: &[Expected {
                finding: "214-cdflib-log-densities",
                points: expected::BINOM_LN_PMF,
            }],
        }
        .run(|p| Outcome::scalar(binomial(p).ln_pmf(successes(p)))),
        Check {
            function: "cdflib::Normal::inverse_ccdf",
            dataset: "norm_isf",
            expected: &[Expected {
                finding: "218-cdflib-normal-inverse-ccdf",
                points: expected::NORMAL_ISF,
            }],
        }
        .run(|p| outcome(Normal::new(0.0, 1.0).inverse_ccdf(p.scalar("q")))),
        Check {
            function: "cdflib::StudentsT::inverse_ccdf",
            dataset: "t_isf",
            expected: &[
                Expected {
                    finding: "213-cdflib-students-t-inverse-ccdf",
                    points: expected::T_ISF_BOUND,
                },
                Expected {
                    finding: "213-cdflib-students-t-inverse-ccdf",
                    points: expected::T_ISF_TINY,
                },
                Expected {
                    finding: "213-cdflib-students-t-inverse-ccdf",
                    points: expected::T_ISF_SEARCH,
                },
            ],
        }
        .run(|p| outcome(StudentsT::new(p.scalar("df")).inverse_ccdf(p.scalar("q")))),
    ];
    finish("cdflib", &results);
}
