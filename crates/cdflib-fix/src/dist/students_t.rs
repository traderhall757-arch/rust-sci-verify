//! The StudentsT distribution, with the items that the patch changes.

use crate::special::pow2;
use crate::tails::{beta_quantile, beta_tail_near_zero};
use crate::traits::ContinuousCdf;

use super::beta::cumbet;
use cdflib::StudentsTError;

/// Student's *t* distribution with *df* > 0 degrees of freedom.
///
/// The methods correspond to CDFLIB's `cdft` (cdflib.f90:6189):
/// `which = 1` is [`cdf`] / [`ccdf`], `which = 2` is [`inverse_cdf`] /
/// [`inverse_ccdf`], `which = 3` is [`search_df`].
///
/// # Example
///
/// ```
/// use cdflib::StudentsT;
/// use cdflib::traits::ContinuousCdf;
///
/// let d = StudentsT::new(10.0);
///
/// // Two-sided 95% critical value
/// let t = d.inverse_cdf(0.975).unwrap();
/// assert!((t - 2.228138852).abs() < 1e-6);
///
/// // Pr[T ≤ 2.228] ≈ 0.975
/// let p = d.cdf(2.228);
/// assert!((p - 0.9749941140914443).abs() < 1e-12);
/// ```
///
/// [`cdf`]: ContinuousCdf::cdf
/// [`ccdf`]: ContinuousCdf::ccdf
/// [`inverse_cdf`]: ContinuousCdf::inverse_cdf
/// [`inverse_ccdf`]: StudentsT::inverse_ccdf
/// [`search_df`]: StudentsT::search_df
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StudentsT {
    df: f64,
}

/// Returns the cumulative *t* distribution (*cum*, *ccum*) at *t* with
/// *df* degrees of freedom (`cumt`, cdflib.f90:7855).
#[inline]
pub(crate) fn cumt(t: f64, df: f64) -> (f64, f64) {
    let xx = df / (df + pow2(t));
    let yy = pow2(t) / (df + pow2(t));
    let (a, oma) = if pow2(t).is_infinite() {
        // Rust only: xx is then 0 or, for a small df, not worth its digits; the
        // tail is a power of it, which can be far from 0.
        let a = beta_tail_near_zero(0.5 * df, 0.5, df.ln() - 2.0 * t.abs().ln());
        (a, 1.0 - a)
    } else {
        cumbet(xx, yy, 0.5 * df, 0.5)
    };
    if t <= 0.0 {
        let cum = 0.5 * a;
        let ccum = oma + cum;
        (cum, ccum)
    } else {
        let ccum = 0.5 * a;
        let cum = oma + ccum;
        (cum, ccum)
    }
}

// Unless P is to be computed, make sure it is legal.
// cdflib.f90:6329-6347 (status -2). Rust also rejects NaN.
#[inline]
fn check_p(p: f64) -> Result<(), StudentsTError> {
    if p < 0.0 || 1.0 < p || p.is_nan() {
        return Err(StudentsTError::PNotInRange(p));
    }
    Ok(())
}

// Unless Q is to be computed, make sure it is legal.
// cdflib.f90:6349-6367 (status -3). Rust also rejects NaN.
#[inline]
fn check_q(q: f64) -> Result<(), StudentsTError> {
    if q < 0.0 || 1.0 < q || q.is_nan() {
        return Err(StudentsTError::QNotInRange(q));
    }
    Ok(())
}

impl StudentsT {
    /// The distribution with these parameters. Stands in for the upstream constructor, which the patch does not
    /// change: the release checks the parameters, and panics if they are no distribution's.
    pub fn new(df: f64) -> Self {
        let _ = cdflib::StudentsT::new(df);
        StudentsT { df }
    }

    /// The *t* for (*p*, *q*), already checked. CDFLIB's `cdft` with `which = 2`
    /// searches for it (cdflib.f90:6406-6444), within 10⁻¹⁰ or 10⁻⁸ *t*; here
    /// *t*²/(*df* + *t*²) is a quantile of the Β distribution.
    fn quantile(&self, p: f64, q: f64) -> f64 {
        let tail = p.min(q);
        if tail == 0.5 {
            return 0.0;
        }
        let point = beta_quantile(0.5, 0.5 * self.df, 1.0 - 2.0 * tail, 2.0 * tail);
        let t = point.odds(self.df, 0.5);
        if p < q {
            -t
        } else {
            t
        }
    }

    /// Returns the quantile *t* such that [ccdf]\(*t*\) = *q*.
    ///
    /// CDFLIB's `cdft` with `which = 2`, with *p* = 1 − *q*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    ///
    /// [ccdf]: crate::traits::ContinuousCdf::ccdf
    #[inline]
    pub fn inverse_ccdf(&self, q: f64) -> Result<f64, StudentsTError> {
        check_q(q)?;
        // Rust only: exact endpoints.
        if q == 0.0 {
            return Ok(f64::INFINITY);
        }
        if q == 1.0 {
            return Ok(f64::NEG_INFINITY);
        }
        Ok(self.quantile(1.0 - q, q))
    }
}

impl ContinuousCdf for StudentsT {
    type Error = StudentsTError;

    /// CDFLIB's `cdft` with `which = 1`.
    #[inline]
    fn cdf(&self, t: f64) -> f64 {
        // Rust only: NaN for a NaN t, which cumt passes to beta_inc; as in
        // the F90, beta_inc can then return a value computed from the other
        // arguments.
        if t.is_nan() {
            return f64::NAN;
        }
        // Calculate P and Q.
        // cdflib.f90:6399
        cumt(t, self.df).0
    }

    /// CDFLIB's `cdft` with `which = 1`.
    #[inline]
    fn ccdf(&self, t: f64) -> f64 {
        // Rust only: NaN for a NaN t, as in cdf.
        if t.is_nan() {
            return f64::NAN;
        }
        // Calculate P and Q.
        // cdflib.f90:6399
        cumt(t, self.df).1
    }

    /// CDFLIB's `cdft` with `which = 2`, with *q* = 1 − *p*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    #[inline]
    fn inverse_cdf(&self, p: f64) -> Result<f64, StudentsTError> {
        check_p(p)?;
        // Rust only: exact endpoints.
        if p == 0.0 {
            return Ok(f64::NEG_INFINITY);
        }
        if p == 1.0 {
            return Ok(f64::INFINITY);
        }
        Ok(self.quantile(p, 1.0 - p))
    }
}
