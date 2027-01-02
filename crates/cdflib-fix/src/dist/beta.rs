//! The Beta distribution, with the items that the patch changes.

use crate::special::{beta_inc, beta_log};
use crate::tails::{beta_density, beta_quantile, beta_tails, exp_times};
use crate::traits::{Continuous, ContinuousCdf};
use cdflib::BetaError;

/// Β distribution with shape parameters *a* > 0 and *b* > 0.
///
/// Defined over the interval [0 . . 1], with density
/// *f*(*x*; *a*, *b*) = *xᵃ* ⁻ ¹ (1 − *x*)*ᵇ* ⁻ ¹ / Β(*a*, *b*).
///
/// The methods correspond to CDFLIB's `cdfbet` (cdflib.f90:2451): `which = 1`
/// is [`cdf`] / [`ccdf`], `which = 2` is [`inverse_cdf`] /
/// [`inverse_ccdf`], `which = 3` is [`search_a`], `which = 4` is
/// [`search_b`].
///
/// # Example
///
/// ```
/// use cdflib::Beta;
/// use cdflib::traits::ContinuousCdf;
///
/// let b = Beta::new(2.0, 5.0);
///
/// // Pr[X ≤ 0.3]
/// let p = b.cdf(0.3);
/// assert!((p - 0.579825).abs() < 1e-12);
///
/// // Compute parameter a given Pr[X ≤ 0.5] = 0.9 and b = 2.0
/// let a = Beta::search_a(0.9, 0.1, 0.5, 2.0).unwrap();
/// assert!((a - 0.4372679774).abs() < 1e-6);
/// ```
///
/// [`cdf`]: ContinuousCdf::cdf
/// [`ccdf`]: ContinuousCdf::ccdf
/// [`inverse_cdf`]: ContinuousCdf::inverse_cdf
/// [`inverse_ccdf`]: Beta::inverse_ccdf
/// [`search_a`]: Beta::search_a
/// [`search_b`]: Beta::search_b
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beta {
    a: f64,
    b: f64,
}

/// Returns the cumulative Β distribution (*cum*, *ccum*) at (*x*, *y*)
/// with parameters *a* and *b* (`cumbet`, cdflib.f90:6723).
///
/// *y* = 1 − *x* is passed separately to preserve its precision.
#[inline]
pub(crate) fn cumbet(x: f64, y: f64, a: f64, b: f64) -> (f64, f64) {
    if x <= 0.0 {
        (0.0, 1.0)
    } else if y <= 0.0 {
        (1.0, 0.0)
    } else {
        // F90 ignores the ierr of beta_inc. Every caller passes x + y = 1
        // and a, b >= 0 not both 0, so with 0 < x and 0 < y beta_inc has no
        // error exit.
        beta_inc(a, b, x, y)
    }
}

/// [`cumbet`], but where CDFLIB's `beta_inc` loses digits: for large parameters
/// and results below 10⁻²⁰⁰.
pub(crate) fn tails(x: f64, y: f64, a: f64, b: f64) -> (f64, f64) {
    beta_tails(a, b, x, y, cumbet(x, y, a, b))
}

// Unless P is to be computed, make sure it is legal.
// cdflib.f90:2601-2619 (status -2). Rust also rejects NaN.
#[inline]
fn check_p(p: f64) -> Result<(), BetaError> {
    if p < 0.0 || 1.0 < p || p.is_nan() {
        return Err(BetaError::PNotInRange(p));
    }
    Ok(())
}

// Unless Q is to be computed, make sure it is legal.
// cdflib.f90:2621-2639 (status -3). Rust also rejects NaN.
#[inline]
fn check_q(q: f64) -> Result<(), BetaError> {
    if q < 0.0 || 1.0 < q || q.is_nan() {
        return Err(BetaError::QNotInRange(q));
    }
    Ok(())
}

impl Beta {
    /// The distribution with these parameters. Stands in for the upstream constructor, which the patch does not
    /// change: the release checks the parameters, and panics if they are no distribution's.
    pub fn new(a: f64, b: f64) -> Self {
        let _ = cdflib::Beta::new(a, b);
        Beta { a, b }
    }

    /// Returns the quantile *x* such that [ccdf]\(*x*\) = *q*.
    ///
    /// CDFLIB's `cdfbet` with `which = 2`, with *p* = 1 − *q*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    ///
    /// [ccdf]: crate::traits::ContinuousCdf::ccdf
    #[inline]
    pub fn inverse_ccdf(&self, q: f64) -> Result<f64, BetaError> {
        check_q(q)?;
        // Rust only: exact endpoints.
        if q == 1.0 {
            return Ok(0.0);
        }
        if q == 0.0 {
            return Ok(1.0);
        }
        // CDFLIB searches for x or y (cdflib.f90:2742-2794), within 1e-10 or a
        // relative 1e-8.
        Ok(beta_quantile(self.a, self.b, 1.0 - q, q).x)
    }
}

impl ContinuousCdf for Beta {
    type Error = BetaError;

    /// CDFLIB's `cdfbet` with `which = 1`, with *y* = 1 − *x*.
    ///
    /// The result can be NaN when *a* or *b* is above about 2·10³⁰⁷, and
    /// is NaN when *a* + *b* overflows, where the F90 never returns; the
    /// searches then return meaningless values (see [`SearchError`]).
    ///
    /// Where CDFLIB's [`beta_inc`] loses digits, for parameters ≥ 1000 and
    /// results below 10⁻²⁰⁰, the result comes from an integral that does not.
    ///
    /// [`SearchError`]: crate::SearchError
    /// [`beta_inc`]: crate::special::beta_inc
    #[inline]
    fn cdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x, which cumbet passes to beta_inc; as in
        // the F90, beta_inc can then return a value computed from the other
        // arguments (b / (a + b) for tiny a and b, for example).
        if x.is_nan() {
            return f64::NAN;
        }
        // Rust only: no status -4 for x outside [0..1] (cdflib.f90:2641-2659);
        // cumbet returns (0, 1) for x <= 0 and (1, 0) for 1 < x.
        // Compute P and Q.
        // cdflib.f90:2735
        // Rust only: beta_inc, but where it loses digits.
        tails(x, 1.0 - x, self.a, self.b).0
    }

    /// CDFLIB's `cdfbet` with `which = 1`, with *y* = 1 − *x*.
    ///
    /// The tail is computed like that of [`cdf`], and can be NaN for huge
    /// parameters.
    ///
    /// [`cdf`]: ContinuousCdf::cdf
    #[inline]
    fn ccdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x, as in cdf.
        if x.is_nan() {
            return f64::NAN;
        }
        // Rust only: no status -4 for x outside [0..1] (cdflib.f90:2641-2659);
        // cumbet returns (0, 1) for x <= 0 and (1, 0) for 1 < x.
        // Compute P and Q.
        // cdflib.f90:2735
        // Rust only: beta_inc, but where it loses digits.
        tails(x, 1.0 - x, self.a, self.b).1
    }

    /// CDFLIB's `cdfbet` with `which = 2`, with *q* = 1 − *p*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    #[inline]
    fn inverse_cdf(&self, p: f64) -> Result<f64, BetaError> {
        check_p(p)?;
        // Rust only: exact endpoints.
        if p == 0.0 {
            return Ok(0.0);
        }
        if p == 1.0 {
            return Ok(1.0);
        }
        // CDFLIB searches for x or y (cdflib.f90:2742-2794), within 1e-10 or a
        // relative 1e-8.
        Ok(beta_quantile(self.a, self.b, p, 1.0 - p).x)
    }
}

impl Continuous for Beta {
    #[inline]
    fn pdf(&self, x: f64) -> f64 {
        if x < 0.0 || 1.0 < x {
            return 0.0;
        }
        match beta_density(self.a, self.b, x, 1.0 - x) {
            Some((ln, factor)) => exp_times(ln, factor),
            None => self.ln_pdf(x).exp(),
        }
    }

    #[inline]
    fn ln_pdf(&self, x: f64) -> f64 {
        if x < 0.0 || 1.0 < x {
            return f64::NEG_INFINITY;
        }
        if let Some((ln, factor)) = beta_density(self.a, self.b, x, 1.0 - x) {
            return factor.ln() + ln.0;
        }
        // For a = 1 the term (a - 1) ln x is 0 at x = 0, and for b = 1 the
        // term (b - 1) ln(1 - x) is 0 at x = 1, where they would be
        // 0 · (-inf).
        let ln_x_term = if self.a == 1.0 && x == 0.0 {
            0.0
        } else {
            (self.a - 1.0) * x.ln()
        };
        // ln_1p keeps the precision of ln(1 - x) for small x, which matters
        // when b is large.
        let ln_y_term = if self.b == 1.0 && x == 1.0 {
            0.0
        } else {
            (self.b - 1.0) * (-x).ln_1p()
        };
        ln_x_term + ln_y_term - beta_log(self.a, self.b)
    }
}
