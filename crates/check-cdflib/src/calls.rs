//! The calls of the functions that `fixes/cdflib/` changes, for the release (`release`) and for `cdflib_fix` with the
//! patch (`fix`): each takes a point of a dataset and returns what the crate gives there.

use cdflib::error::SearchError;
use cdflib::traits::{Continuous, ContinuousCdf, Discrete, DiscreteCdf};
use harness::{Outcome, Point};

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

/// SciPy's `binom.isf`, the smallest whole k with S(k) <= q, from the crate's
/// inverse, the real s in [0, n] with S(s) = q on the continuous extension of
/// the survival function, as documented: S decreases, so k is s rounded up.
/// "Answer below 0" means S(0) < q already, so k = 0.
fn rounded_up(s: Result<f64, cdflib::BinomialError>) -> Outcome {
    match s {
        Err(cdflib::BinomialError::Search(SearchError::AnswerBelowLowerBound { .. })) => {
            Outcome::scalar(0.0)
        }
        s => outcome(s.map(f64::ceil)),
    }
}

macro_rules! calls {
    ($name:ident, $krate:ident) => {
        pub(crate) mod $name {
            use super::*;
            use $krate::{Beta, Binomial, ChiSquared, FisherSnedecor, Gamma, Normal, StudentsT};

            fn normal() -> Normal {
                Normal::new(0.0, 1.0)
            }
            fn students_t(p: &Point) -> StudentsT {
                StudentsT::new(p.scalar("df"))
            }
            fn gamma(p: &Point) -> Gamma {
                Gamma::new(p.scalar("a"), 1.0)
            }
            /// The chi-squared variable that is twice the gamma variable of the point.
            fn doubled(p: &Point) -> ChiSquared {
                ChiSquared::new(2.0 * p.scalar("a"))
            }
            fn beta(p: &Point) -> Beta {
                Beta::new(p.scalar("a"), p.scalar("b"))
            }
            fn f(p: &Point) -> FisherSnedecor {
                FisherSnedecor::new(p.scalar("d1"), p.scalar("d2"))
            }
            fn binomial(p: &Point) -> Binomial {
                Binomial::new(whole(p, "n"), p.scalar("p"))
            }

            pub(crate) fn normal_cdf(p: &Point) -> Outcome {
                Outcome::scalar(normal().cdf(p.scalar("x")))
            }
            pub(crate) fn normal_ccdf(p: &Point) -> Outcome {
                Outcome::scalar(normal().ccdf(p.scalar("x")))
            }
            pub(crate) fn normal_quantile(p: &Point) -> Outcome {
                outcome(normal().inverse_cdf(p.scalar("p")))
            }
            pub(crate) fn normal_upper_quantile(p: &Point) -> Outcome {
                outcome(normal().inverse_ccdf(p.scalar("q")))
            }
            pub(crate) fn t_cdf(p: &Point) -> Outcome {
                Outcome::scalar(students_t(p).cdf(p.scalar("x")))
            }
            pub(crate) fn t_ccdf(p: &Point) -> Outcome {
                Outcome::scalar(students_t(p).ccdf(p.scalar("x")))
            }
            pub(crate) fn t_quantile(p: &Point) -> Outcome {
                outcome(students_t(p).inverse_cdf(p.scalar("p")))
            }
            pub(crate) fn t_upper_quantile(p: &Point) -> Outcome {
                outcome(students_t(p).inverse_ccdf(p.scalar("q")))
            }
            pub(crate) fn gamma_cdf(p: &Point) -> Outcome {
                Outcome::scalar(gamma(p).cdf(p.scalar("x")))
            }
            pub(crate) fn gamma_ccdf(p: &Point) -> Outcome {
                Outcome::scalar(gamma(p).ccdf(p.scalar("x")))
            }
            pub(crate) fn gamma_pdf(p: &Point) -> Outcome {
                Outcome::scalar(gamma(p).pdf(p.scalar("x")))
            }
            pub(crate) fn gamma_quantile(p: &Point) -> Outcome {
                outcome(gamma(p).inverse_cdf(p.scalar("p")))
            }
            pub(crate) fn gamma_upper_quantile(p: &Point) -> Outcome {
                outcome(gamma(p).inverse_ccdf(p.scalar("q")))
            }
            pub(crate) fn chi2_cdf(p: &Point) -> Outcome {
                Outcome::scalar(doubled(p).cdf(2.0 * p.scalar("x")))
            }
            pub(crate) fn chi2_ccdf(p: &Point) -> Outcome {
                Outcome::scalar(doubled(p).ccdf(2.0 * p.scalar("x")))
            }
            pub(crate) fn chi2_pdf(p: &Point) -> Outcome {
                Outcome::scalar(ChiSquared::new(p.scalar("df")).pdf(p.scalar("x")))
            }
            pub(crate) fn chi2_quantile(p: &Point) -> Outcome {
                outcome(doubled(p).inverse_cdf(p.scalar("p")).map(|x| 0.5 * x))
            }
            pub(crate) fn chi2_upper_quantile(p: &Point) -> Outcome {
                outcome(ChiSquared::new(p.scalar("df")).inverse_ccdf(p.scalar("q")))
            }
            pub(crate) fn beta_cdf(p: &Point) -> Outcome {
                Outcome::scalar(beta(p).cdf(p.scalar("x")))
            }
            pub(crate) fn beta_ccdf(p: &Point) -> Outcome {
                Outcome::scalar(beta(p).ccdf(p.scalar("x")))
            }
            pub(crate) fn beta_pdf(p: &Point) -> Outcome {
                Outcome::scalar(beta(p).pdf(p.scalar("x")))
            }
            pub(crate) fn beta_quantile(p: &Point) -> Outcome {
                outcome(beta(p).inverse_cdf(p.scalar("p")))
            }
            pub(crate) fn beta_upper_quantile(p: &Point) -> Outcome {
                outcome(beta(p).inverse_ccdf(p.scalar("q")))
            }
            pub(crate) fn f_cdf(p: &Point) -> Outcome {
                Outcome::scalar(f(p).cdf(p.scalar("x")))
            }
            pub(crate) fn f_ccdf(p: &Point) -> Outcome {
                Outcome::scalar(f(p).ccdf(p.scalar("x")))
            }
            pub(crate) fn f_quantile(p: &Point) -> Outcome {
                outcome(f(p).inverse_cdf(p.scalar("p")))
            }
            pub(crate) fn f_upper_quantile(p: &Point) -> Outcome {
                outcome(f(p).inverse_ccdf(p.scalar("q")))
            }
            pub(crate) fn binomial_cdf(p: &Point) -> Outcome {
                Outcome::scalar(binomial(p).cdf(whole(p, "k")))
            }
            pub(crate) fn binomial_ccdf(p: &Point) -> Outcome {
                Outcome::scalar(binomial(p).ccdf(whole(p, "k")))
            }
            pub(crate) fn binomial_pmf(p: &Point) -> Outcome {
                Outcome::scalar(binomial(p).pmf(whole(p, "k")))
            }
            pub(crate) fn binomial_ln_pmf(p: &Point) -> Outcome {
                Outcome::scalar(binomial(p).ln_pmf(whole(p, "k")))
            }
            pub(crate) fn binomial_upper_quantile(p: &Point) -> Outcome {
                rounded_up(binomial(p).inverse_ccdf(p.scalar("q")))
            }
        }
    };
}

calls!(release, cdflib);
calls!(fix, cdflib_fix);
