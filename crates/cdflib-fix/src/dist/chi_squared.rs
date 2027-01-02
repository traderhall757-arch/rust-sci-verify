//! The ChiSquared distribution, with the items that the patch changes.

use crate::special::gamma_log;
use crate::tails::{exp_times, gamma_density, gamma_quantile, gamma_tail};
use crate::traits::{Continuous, ContinuousCdf};
use cdflib::ChiSquaredError;

/// χ² distribution with *df* degrees of freedom.
///
/// χ²(*df*) is Γ(*df*/2, 2) in shape-scale parameterization. The
/// CDF reduces to the regularized incomplete Γ function:
/// *F*(*x*; *df*) = *P*(*df*/2, *x*/2).
///
/// The methods correspond to CDFLIB's `cdfchi` (cdflib.f90:3340):
/// `which = 1` is [`cdf`] / [`ccdf`], `which = 2` is [`inverse_cdf`] /
/// [`inverse_ccdf`], `which = 3` is [`search_df`].
///
/// # Example
///
/// ```
/// use cdflib::ChiSquared;
/// use cdflib::traits::ContinuousCdf;
///
/// let c = ChiSquared::new(5.0);
///
/// // Pr[X ≤ 11.07] ≈ 0.95
/// let p = c.cdf(11.07);
/// assert!((p - 0.9499903813775945).abs() < 1e-12);
///
/// // Compute df given Pr[X ≤ 3.84] = 0.95
/// let df = ChiSquared::search_df(0.95, 0.05, 3.84).unwrap();
/// assert!((df - 0.9994101496).abs() < 1e-6);
/// ```
///
/// [`cdf`]: ContinuousCdf::cdf
/// [`ccdf`]: ContinuousCdf::ccdf
/// [`inverse_cdf`]: ContinuousCdf::inverse_cdf
/// [`inverse_ccdf`]: ChiSquared::inverse_ccdf
/// [`search_df`]: ChiSquared::search_df
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChiSquared {
    df: f64,
}

// Unless P is to be computed, make sure it is legal.
// cdflib.f90:3484-3502 (status -2). Rust also rejects NaN.
#[inline]
fn check_p(p: f64) -> Result<(), ChiSquaredError> {
    if p < 0.0 || 1.0 < p || p.is_nan() {
        return Err(ChiSquaredError::PNotInRange(p));
    }
    Ok(())
}

// Unless Q is to be computed, make sure it is legal.
// cdflib.f90:3504-3522 (status -3). Rust also rejects NaN.
#[inline]
fn check_q(q: f64) -> Result<(), ChiSquaredError> {
    if q < 0.0 || 1.0 < q || q.is_nan() {
        return Err(ChiSquaredError::QNotInRange(q));
    }
    Ok(())
}

impl ChiSquared {
    /// The distribution with these parameters. Stands in for the upstream constructor, which the patch does not
    /// change: the release checks the parameters, and panics if they are no distribution's.
    pub fn new(df: f64) -> Self {
        let _ = cdflib::ChiSquared::new(df);
        ChiSquared { df }
    }

    /// Returns the quantile *x* such that [ccdf]\(*x*\) = *q*.
    ///
    /// CDFLIB's `cdfchi` with `which = 2`, with *p* = 1 − *q*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    ///
    /// [ccdf]: crate::traits::ContinuousCdf::ccdf
    #[inline]
    pub fn inverse_ccdf(&self, q: f64) -> Result<f64, ChiSquaredError> {
        check_q(q)?;
        // Rust only: exact endpoints.
        if q == 1.0 {
            return Ok(0.0);
        }
        if q == 0.0 {
            return Ok(f64::INFINITY);
        }
        // CDFLIB searches for x (cdflib.f90:3584-3628), within 1e-10 or 1e-8 x.
        Ok(2.0 * gamma_quantile(0.5 * self.df, 1.0 - q, q))
    }
}

impl ContinuousCdf for ChiSquared {
    type Error = ChiSquaredError;

    /// CDFLIB's `cdfchi` with `which = 1`.
    ///
    /// Where CDFLIB's [`gamma_inc`] loses digits, for *df* ≥ 2000 and results
    /// below 10⁻²⁰⁰, the result comes from an integral that does not.
    ///
    /// [`gamma_inc`]: crate::special::gamma_inc
    #[inline]
    fn cdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x.
        if x.is_nan() {
            return f64::NAN;
        }
        // Rust only: exact endpoint at +inf, where cumchi gives NaN.
        if x == f64::INFINITY {
            return 1.0;
        }
        // Rust only: no status -4 for x < 0 (cdflib.f90:3524-3535); cumchi
        // returns (0, 1) there.
        // Calculate P and Q.
        // cdflib.f90:3570-3578. F90 sets status 10 for the error value of
        // gamma_inc by testing porq, which is not set when which = 1.
        // Rust only: cumchi, but where gamma_inc loses digits or fails.
        gamma_tail(0.5 * self.df, 0.5 * x, false)
    }

    /// CDFLIB's `cdfchi` with `which = 1`.
    ///
    /// The tail is computed like that of [`cdf`].
    ///
    /// [`cdf`]: ContinuousCdf::cdf
    #[inline]
    fn ccdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x.
        if x.is_nan() {
            return f64::NAN;
        }
        // Rust only: exact endpoint at +inf, where cumchi gives NaN.
        if x == f64::INFINITY {
            return 0.0;
        }
        // Rust only: no status -4 for x < 0 (cdflib.f90:3524-3535); cumchi
        // returns (0, 1) there.
        // Calculate P and Q.
        // cdflib.f90:3570-3578. F90 sets status 10 for the error value of
        // gamma_inc by testing porq, which is not set when which = 1.
        // Rust only: cumchi, but where gamma_inc loses digits or fails.
        gamma_tail(0.5 * self.df, 0.5 * x, true)
    }

    /// CDFLIB's `cdfchi` with `which = 2`, with *q* = 1 − *p*.
    /// The quantile does not come from CDFLIB's search, which stops within 10⁻¹⁰ or a
    /// relative 10⁻⁸ of it: its relative error is at most about 2·10⁻¹³.
    #[inline]
    fn inverse_cdf(&self, p: f64) -> Result<f64, ChiSquaredError> {
        check_p(p)?;
        // Rust only: exact endpoints.
        if p == 0.0 {
            return Ok(0.0);
        }
        if p == 1.0 {
            return Ok(f64::INFINITY);
        }
        // CDFLIB searches for x (cdflib.f90:3584-3628), within 1e-10 or 1e-8 x.
        Ok(2.0 * gamma_quantile(0.5 * self.df, p, 1.0 - p))
    }
}

impl Continuous for ChiSquared {
    #[inline]
    fn pdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            return 0.0;
        }
        let a = 0.5 * self.df;
        match gamma_density(a, (0.5 * x, 0.0), x) {
            Some((ln, factor)) => exp_times(ln, factor),
            None => self.ln_pdf(x).exp(),
        }
    }

    #[inline]
    fn ln_pdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            return f64::NEG_INFINITY;
        }
        // The density tends to 0 as x tends to +inf, where the expression
        // below would be inf - inf, or 0 * inf for df = 2.
        if x == f64::INFINITY {
            return f64::NEG_INFINITY;
        }
        let k = self.df / 2.0;
        if let Some((ln, factor)) = gamma_density(k, (0.5 * x, 0.0), x) {
            return factor.ln() + ln.0;
        }
        // ln f(x) = -(k ln 2 + ln Γ(k)) + (k - 1) ln x - x/2. Where k is
        // subnormal or 0, so that df/2 loses digits or underflows, ln Γ(k)
        // is computed as -ln k = ln 2 - ln df, with an absolute error below
        // 1e-307.
        let ln_gamma_k = if k < f64::MIN_POSITIVE {
            2.0_f64.ln() - self.df.ln()
        } else {
            gamma_log(k)
        };
        // For k = 1 the term (k - 1) ln x is 0 at x = 0, where it would be
        // 0 · (-inf).
        let ln_x_term = if k == 1.0 && x == 0.0 {
            0.0
        } else {
            (k - 1.0) * x.ln()
        };
        -(k * 2.0_f64.ln() + ln_gamma_k) + ln_x_term - x / 2.0
    }
}
