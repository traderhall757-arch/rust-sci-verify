//! The Binomial distribution, with the items that the patch changes.

use crate::error::SearchError;
use crate::special::beta_log;
use crate::tails::{beta_density, beta_excess, count_quantile, exp_times};
use crate::traits::{Discrete, DiscreteCdf};

use super::beta::tails;
use cdflib::BinomialError;

/// Binomial distribution with *n* trials and success probability *pr*.
///
/// Models the number of successes in a sequence of *n* independent
/// Bernoulli trials. The CDF reduces to the incomplete Β
/// (Abramowitz–Stegun 26.5.24):
/// Pr[*S* ≤ *s*] = *I*₁ ₋ ₚᵣ(*n* − *s*, *s* + 1).
///
/// The methods correspond to CDFLIB's `cdfbin` (cdflib.f90:2890), whose
/// XN is *n*: `which = 1` is [`cdf`] / [`ccdf`], `which = 2` is
/// [`inverse_ccdf`], `which = 3` is [`search_trials`], `which = 4` is
/// [`search_pr`].
///
/// # Notes
///
/// [`Entropy`] is not implemented.
///
/// # Example
///
/// ```
/// use cdflib::Binomial;
/// use cdflib::traits::{Discrete, DiscreteCdf};
///
/// let b = Binomial::new(10, 0.3);
///
/// // Probability of 3 or fewer successes in 10 trials
/// let cdf = b.cdf(3);
/// assert!((cdf - 0.6496107184).abs() < 1e-12);
///
/// // Compute success probability given Pr[S ≤ 2] = 0.5 and n = 10
/// let pr = Binomial::search_pr(0.5, 0.5, 10, 2).unwrap();
/// assert!((pr - 0.2585747233).abs() < 1e-6);
/// ```
///
/// [`Entropy`]: crate::traits::Entropy
/// [`cdf`]: DiscreteCdf::cdf
/// [`ccdf`]: DiscreteCdf::ccdf
/// [`inverse_ccdf`]: Binomial::inverse_ccdf
/// [`search_trials`]: Binomial::search_trials
/// [`search_pr`]: Binomial::search_pr
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Binomial {
    n: u64,
    pr: f64,
}

/// [`cumbin`], but where CDFLIB's `beta_inc` loses digits.
fn binomial_tails(s: f64, xn: f64, pr: f64) -> (f64, f64) {
    if s < xn {
        let (ccum, cum) = tails(pr, 1.0 - pr, s + 1.0, xn - s);
        (cum, ccum)
    } else {
        (1.0, 0.0)
    }
}

// Unless Q is to be computed, make sure it is legal.
// cdflib.f90:3065-3083 (status -3). Rust also rejects NaN.
#[inline]
fn check_q(q: f64) -> Result<(), BinomialError> {
    if q < 0.0 || 1.0 < q || q.is_nan() {
        return Err(BinomialError::QNotInRange(q));
    }
    Ok(())
}

impl Binomial {
    /// The distribution with these parameters. Stands in for the upstream constructor, which the patch does not
    /// change: the release checks the parameters, and panics if they are no distribution's.
    pub fn new(n: u64, pr: f64) -> Self {
        let _ = cdflib::Binomial::new(n, pr);
        Binomial { n, pr }
    }

    /// Returns the real-valued *s* such that [cdf]\(*s*\) = 1 − *q* on the
    /// continuous extension of the CDF, in [0 . . *n*].
    ///
    /// CDFLIB's `cdfbin` with `which = 2`, with *p* = 1 − *q*. Rounded up, the
    /// result is the smallest whole *s* with [ccdf]\(*s*\) ≤ *q*. Where
    /// [ccdf]\(0\) is below *q*, as for *pr* = 0, it is
    /// [`SearchError::AnswerBelowLowerBound`]. At *q* = 0 the result is *n*, or 0
    /// for *pr* = 0.
    ///
    /// [cdf]: crate::traits::DiscreteCdf::cdf
    /// [ccdf]: crate::traits::DiscreteCdf::ccdf
    /// [`SearchError::AnswerBelowLowerBound`]: crate::error::SearchError::AnswerBelowLowerBound
    #[inline]
    pub fn inverse_ccdf(&self, q: f64) -> Result<f64, BinomialError> {
        check_q(q)?;
        let xn = self.n as f64;
        let pr = self.pr;
        // Rust only: exact endpoints. ccdf(s) is 1 below n for pr = 1, and below
        // s = 0 for every other pr; it is 0 from n on, and everywhere for
        // pr = 0.
        if q == 0.0 || q == 1.0 {
            return match (q == 0.0, pr) {
                (true, 0.0) | (false, 1.0) => Ok(0.0),
                (true, _) => Ok(xn),
                (false, _) => Err(SearchError::AnswerBelowLowerBound { bound: 0.0 }.into()),
            };
        }
        let p = 1.0 - q;

        // Calculate S. CDFLIB searches for it from s = 5 on
        // (cdflib.f90:3194-3232), within 1e-10 or 1e-8 s.
        count_quantile(xn, |s| {
            if s >= xn {
                f64::INFINITY
            } else if p <= q {
                beta_excess(xn - s, s + 1.0, 1.0 - pr, pr, p)
            } else {
                -beta_excess(s + 1.0, xn - s, pr, 1.0 - pr, q)
            }
        })
        .ok_or_else(|| SearchError::AnswerBelowLowerBound { bound: 0.0 }.into())
    }

    /// The mass at 0 < *s* < *n* as ln of the terms of Β(*s*, *n* − *s*) and a factor:
    /// 1 / Β(*s*, *n* − *s*) is *s* (*n* − *s*) / *n* times the binomial coefficient.
    fn density(&self, s: u64) -> Option<((f64, f64), f64)> {
        let (n, k) = (self.n as f64, s as f64);
        if s == 0 || s == self.n {
            return None;
        }
        let (ln, _) = beta_density(k, n - k, self.pr, 1.0 - self.pr)?;
        Some((ln, n / k / (n - k)))
    }
}

impl DiscreteCdf for Binomial {
    type Error = BinomialError;

    /// CDFLIB's `cdfbin` with `which = 1`, with *ompr* = 1 − *pr*.
    #[inline]
    fn cdf(&self, s: u64) -> f64 {
        // Rust only: no status -4 for n < s (cdflib.f90:3108-3114); cumbin
        // returns (1, 0) there. The test s < 0 is vacuous for a u64.
        // Calculate P and Q.
        // cdflib.f90:3187
        binomial_tails(s as f64, self.n as f64, self.pr).0
    }

    /// CDFLIB's `cdfbin` with `which = 1`, with *ompr* = 1 − *pr*.
    #[inline]
    fn ccdf(&self, s: u64) -> f64 {
        // Rust only: no status -4 for n < s (cdflib.f90:3108-3114); cumbin
        // returns (1, 0) there. The test s < 0 is vacuous for a u64.
        // Calculate P and Q.
        // cdflib.f90:3187
        binomial_tails(s as f64, self.n as f64, self.pr).1
    }

    /// The release's, which the patch does not change.
    fn inverse_cdf(&self, p: f64) -> Result<u64, BinomialError> {
        cdflib::Binomial::new(self.n, self.pr).inverse_cdf(p)
    }
}

impl Discrete for Binomial {
    #[inline]
    fn pmf(&self, s: u64) -> f64 {
        if s > self.n {
            return 0.0;
        }
        match self.density(s) {
            Some((ln, factor)) => exp_times(ln, factor),
            None => self.ln_pmf(s).exp(),
        }
    }

    #[inline]
    fn ln_pmf(&self, s: u64) -> f64 {
        if s > self.n {
            return f64::NEG_INFINITY;
        }
        let n = self.n as f64;
        let sf = s as f64;
        let pr = self.pr;
        if let Some((ln, factor)) = self.density(s) {
            return factor.ln() + ln.0;
        }
        // At the ends and for pr = 0 or 1, where nothing cancels:
        // ln C(n,s) + s ln pr + (n-s) ln(1-pr). ln C(n,s) is computed as
        // -ln(n+1) - ln B(s+1, n-s+1), which does not cancel for large n,
        // and is exactly 0 where C(n,s) = 1; ln(1-pr) is computed as
        // ln_1p(-pr), which keeps its precision for small pr.
        let log_c = if s == 0 || s == self.n {
            0.0
        } else {
            -(n + 1.0).ln() - beta_log(sf + 1.0, n - sf + 1.0)
        };
        let log_pr = if pr == 0.0 {
            if s == 0 {
                0.0
            } else {
                f64::NEG_INFINITY
            }
        } else {
            sf * pr.ln()
        };
        let log_q = if pr == 1.0 {
            if s == self.n {
                0.0
            } else {
                f64::NEG_INFINITY
            }
        } else {
            (n - sf) * (-pr).ln_1p()
        };
        log_c + log_pr + log_q
    }
}
