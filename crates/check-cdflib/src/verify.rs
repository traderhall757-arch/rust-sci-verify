use cdflib::error::SearchError;
use cdflib::{Beta, Binomial, BinomialError, ChiSquared, FisherSnedecor, Gamma};
use harness::{Check, Expected, Outcome, Point, finish};

use crate::expected;

/// The crate's value, or its error.
fn outcome<E: std::fmt::Display>(r: Result<f64, E>) -> Outcome {
    match r {
        Ok(v) => Outcome::scalar(v),
        Err(e) => Outcome::Error(e.to_string()),
    }
}

/// SciPy's `binom.isf`, the smallest whole k with S(k) <= q, from the crate's
/// inverse, the real s in [0, n] with S(s) = q on the continuous extension of
/// the survival function, as documented: S decreases, so k is s rounded up.
/// "Answer below 0" means S(0) < q already, so k = 0.
fn binomial_isf(p: &Point) -> Outcome {
    let n = p.scalar("n");
    assert!(n.fract() == 0.0 && (1.0..=1e15).contains(&n), "{n} trials");
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "n is a whole number from 1 to 1e15 (asserted above)"
    )]
    let n = n as u64;
    match Binomial::new(n, p.scalar("p")).inverse_ccdf(p.scalar("q")) {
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
    ];
    finish("cdflib", &results);
}
