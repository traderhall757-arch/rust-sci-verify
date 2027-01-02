//! The FisherSnedecor distribution, with the items that the patch changes.

use crate::tails::{beta_quantile, beta_tail_near_zero};
use crate::traits::ContinuousCdf;

use super::beta::tails;
use cdflib::FisherSnedecorError;

/// Fisher–Snedecor (*F*) distribution with *dfn* numerator and *dfd*
/// denominator degrees of freedom.
///
/// The CDF reduces to the incomplete Β (Abramowitz–Stegun 26.6.2).
///
/// The methods correspond to CDFLIB's `cdff` (cdflib.f90:4028):
/// `which = 1` is [`cdf`] / [`ccdf`], `which = 2` is [`inverse_cdf`] /
/// [`inverse_ccdf`], `which = 3` is [`search_dfn`], `which = 4` is
/// [`search_dfd`]. As CDFLIB warns, the CDF need not be monotone in either
/// degrees of freedom, so a search finds one of possibly two solutions.
///
/// # Example
///
/// ```
/// use cdflib::FisherSnedecor;
/// use cdflib::traits::ContinuousCdf;
///
/// let f = FisherSnedecor::new(5.0, 10.0);
///
/// // Pr[X ≤ 3.33]
/// let p = f.cdf(3.33);
/// assert!((p - 0.9501687242027787).abs() < 1e-12);
///
/// // Compute numerator df given Pr[X ≤ 3.33] = 0.95 and dfd = 10
/// let dfn = FisherSnedecor::search_dfn(0.95, 0.05, 3.33, 10.0).unwrap();
/// assert!((dfn - 4.967304933).abs() < 1e-6);
/// ```
///
/// [`cdf`]: ContinuousCdf::cdf
/// [`ccdf`]: ContinuousCdf::ccdf
/// [`inverse_cdf`]: ContinuousCdf::inverse_cdf
/// [`inverse_ccdf`]: FisherSnedecor::inverse_ccdf
/// [`search_dfn`]: FisherSnedecor::search_dfn
/// [`search_dfd`]: FisherSnedecor::search_dfd
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FisherSnedecor {
    dfn: f64,
    dfd: f64,
}

/// [`cumf`], but where CDFLIB's `beta_inc` loses digits.
fn f_tails(f: f64, dfn: f64, dfd: f64) -> (f64, f64) {
    if f <= 0.0 {
        return (0.0, 1.0);
    }
    let (xx, yy) = arguments(f, dfn, dfd);
    // Rust only: where one of the two underflows, as it does where dfn f
    // overflows, its tail is a power of it, which can be far from 0.
    let ln_odds = || dfn.ln() - dfd.ln() + f.ln();
    if xx < f64::MIN_POSITIVE && f.is_finite() {
        let (ccum, cum) = beta_tail_near_zero(0.5 * dfd, 0.5 * dfn, -ln_odds());
        return (cum, ccum);
    }
    if yy < f64::MIN_POSITIVE {
        return beta_tail_near_zero(0.5 * dfn, 0.5 * dfd, ln_odds());
    }
    let (ccum, cum) = tails(xx, yy, 0.5 * dfd, 0.5 * dfn);
    (cum, ccum)
}

/// *xx* = *dfd* / (*dfd* + *dfn*·*f*) and its complement.
fn arguments(f: f64, dfn: f64, dfd: f64) -> (f64, f64) {
    let prod = dfn * f;
    // XX is such that the incomplete beta with parameters DFD/2 and DFN/2
    // evaluated at XX is 1 - CUM or CCUM. YY is 1 - XX. Calculate the
    // smaller of XX and YY accurately.
    let dsum = dfd + prod;
    let mut xx = dfd / dsum;
    let yy;
    if 0.5 < xx {
        yy = prod / dsum;
        xx = 1.0 - yy;
    } else {
        yy = 1.0 - xx;
    }
    (xx, yy)
}

// Unless P is to be computed, make sure it is legal.
// cdflib.f90:4176-4194 (status -2). Rust also rejects NaN.
#[inline]
fn check_p(p: f64) -> Result<(), FisherSnedecorError> {
    if p < 0.0 || 1.0 < p || p.is_nan() {
        return Err(FisherSnedecorError::PNotInRange(p));
    }
    Ok(())
}

// Unless Q is to be computed, make sure it is legal.
// cdflib.f90:4196-4214 (status -3). Rust also rejects NaN.
#[inline]
fn check_q(q: f64) -> Result<(), FisherSnedecorError> {
    if q < 0.0 || 1.0 < q || q.is_nan() {
        return Err(FisherSnedecorError::QNotInRange(q));
    }
    Ok(())
}

impl FisherSnedecor {
    /// The distribution with these parameters. Stands in for the upstream constructor, which the patch does not
    /// change: the release checks the parameters, and panics if they are no distribution's.
    pub fn new(dfn: f64, dfd: f64) -> Self {
        let _ = cdflib::FisherSnedecor::new(dfn, dfd);
        FisherSnedecor { dfn, dfd }
    }

    /// The quantile for (*p*, *q*), already checked. CDFLIB's `cdff` with
    /// `which = 2` searches for it (cdflib.f90:4278-4318), within 10⁻¹⁰ or
    /// 10⁻⁸ *f*; here it is *dfd*/*dfn* times the odds of a Β quantile.
    fn quantile(&self, p: f64, q: f64) -> f64 {
        beta_quantile(0.5 * self.dfn, 0.5 * self.dfd, p, q).odds(self.dfd / self.dfn, 1.0)
    }

    /// Returns the quantile *f* such that [ccdf]\(*f*\) = *q*.
    ///
    /// CDFLIB's `cdff` with `which = 2`, with *p* = 1 − *q*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    ///
    /// [ccdf]: crate::traits::ContinuousCdf::ccdf
    #[inline]
    pub fn inverse_ccdf(&self, q: f64) -> Result<f64, FisherSnedecorError> {
        check_q(q)?;
        // Rust only: exact endpoints.
        if q == 1.0 {
            return Ok(0.0);
        }
        if q == 0.0 {
            return Ok(f64::INFINITY);
        }
        Ok(self.quantile(1.0 - q, q))
    }
}

impl ContinuousCdf for FisherSnedecor {
    type Error = FisherSnedecorError;

    /// CDFLIB's `cdff` with `which = 1`.
    ///
    /// The result can be NaN when *dfn* or *dfd* is above about
    /// 2·10³⁰⁷, where the F90 never returns; the searches then return
    /// meaningless values (see [`SearchError`]).
    ///
    /// Where CDFLIB's [`beta_inc`] loses digits, for degrees of freedom ≥ 2000
    /// and results below 10⁻²⁰⁰, the result comes from an integral that does not.
    ///
    /// Where *dfd* + *dfn*·*f* overflows, or *dfd*/(*dfn*·*f*) or its inverse
    /// underflows, the tails come from the first term of their series. The
    /// searches do not have that, and are then meaningless.
    ///
    /// [`SearchError`]: crate::SearchError
    /// [`beta_inc`]: crate::special::beta_inc
    #[inline]
    fn cdf(&self, f: f64) -> f64 {
        // Rust only: NaN for a NaN f, which cumf passes to beta_inc; as in
        // the F90, beta_inc can then return a value computed from the other
        // arguments.
        if f.is_nan() {
            return f64::NAN;
        }
        // Rust only: no status -4 for f < 0 (cdflib.f90:4216-4227); cumf
        // returns (0, 1) there.
        // Calculate P and Q.
        // cdflib.f90:4271
        f_tails(f, self.dfn, self.dfd).0
    }

    /// CDFLIB's `cdff` with `which = 1`.
    ///
    /// The result can be NaN for huge parameters, as described for [`cdf`].
    ///
    /// [`cdf`]: ContinuousCdf::cdf
    #[inline]
    fn ccdf(&self, f: f64) -> f64 {
        // Rust only: NaN for a NaN f, as in cdf.
        if f.is_nan() {
            return f64::NAN;
        }
        // Rust only: no status -4 for f < 0 (cdflib.f90:4216-4227); cumf
        // returns (0, 1) there.
        // Calculate P and Q.
        // cdflib.f90:4271
        f_tails(f, self.dfn, self.dfd).1
    }

    /// CDFLIB's `cdff` with `which = 2`, with *q* = 1 − *p*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    #[inline]
    fn inverse_cdf(&self, p: f64) -> Result<f64, FisherSnedecorError> {
        check_p(p)?;
        // Rust only: exact endpoints.
        if p == 0.0 {
            return Ok(0.0);
        }
        if p == 1.0 {
            return Ok(f64::INFINITY);
        }
        Ok(self.quantile(p, 1.0 - p))
    }
}
