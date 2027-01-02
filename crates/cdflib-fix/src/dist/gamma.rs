//! The Gamma distribution, with the items that the patch changes.

use crate::special::gamma_log;
use crate::tails::{exp_times, gamma_density, gamma_quantile, gamma_tail, product};
use crate::traits::{Continuous, ContinuousCdf};
use cdflib::GammaError;

/// Γ distribution with *α* > 0 (shape) and *β* > 0 (rate). Mean = *α*/*β*.
///
/// Density *f*(*x*; *α*, *β*) = (*βᵅ* / Γ(*α*)) · *xᵅ* ⁻ ¹ · exp(−*β*·*x*) for
/// *x* > 0. The CDF reduces to the regularized incomplete Γ function:
/// *F*(*x*; *α*, *β*) = *P*(*α*, *β*·*x*).
///
/// The methods correspond to CDFLIB's `cdfgam` (cdflib.f90:4854):
/// `which = 1` is [`cdf`] / [`ccdf`], `which = 2` is [`inverse_cdf`] /
/// [`inverse_ccdf`], `which = 3` is [`search_shape`], `which = 4` is
/// [`search_rate`].
///
/// # Note on naming
///
/// CDFLIB's `cdfgam` calls its second parameter SCALE, but uses it as the
/// **rate** *β* (the density is proportional to
/// *t*^(SHAPE − 1) · exp(−SCALE · *t*)), not as the conventional scale
/// *θ* = 1/*β*. With shape-scale parameters, pass `rate = 1.0 / scale`.
///
/// # Example
///
/// ```
/// use cdflib::Gamma;
/// use cdflib::traits::ContinuousCdf;
///
/// let g = Gamma::new(2.0, 1.0);
///
/// // Pr[X ≤ 2.0] = 1 - 3 e⁻²
/// let p = g.cdf(2.0);
/// assert!((p - 0.5939941502901619).abs() < 1e-12);
///
/// // Compute shape parameter given Pr[X ≤ 5.0] = 0.9 and rate = 2.0
/// let shape = Gamma::search_shape(0.9, 0.1, 5.0, 2.0).unwrap();
/// assert!((shape - 6.574843866).abs() < 1e-6);
/// ```
///
/// [`cdf`]: ContinuousCdf::cdf
/// [`ccdf`]: ContinuousCdf::ccdf
/// [`inverse_cdf`]: ContinuousCdf::inverse_cdf
/// [`inverse_ccdf`]: Gamma::inverse_ccdf
/// [`search_shape`]: Gamma::search_shape
/// [`search_rate`]: Gamma::search_rate
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gamma {
    shape: f64,
    rate: f64,
}

// Unless P is to be computed, make sure it is legal.
// cdflib.f90:5003-5021 (status -2). Rust also rejects NaN.
#[inline]
fn check_p(p: f64) -> Result<(), GammaError> {
    if p < 0.0 || 1.0 < p || p.is_nan() {
        return Err(GammaError::PNotInRange(p));
    }
    Ok(())
}

// Unless Q is to be computed, make sure it is legal.
// cdflib.f90:5023-5041 (status -3). Rust also rejects NaN.
#[inline]
fn check_q(q: f64) -> Result<(), GammaError> {
    if q < 0.0 || 1.0 < q || q.is_nan() {
        return Err(GammaError::QNotInRange(q));
    }
    Ok(())
}

impl Gamma {
    /// The distribution with these parameters. Stands in for the upstream constructor, which the patch does not
    /// change: the release checks the parameters, and panics if they are no distribution's.
    pub fn new(shape: f64, rate: f64) -> Self {
        let _ = cdflib::Gamma::new(shape, rate);
        Gamma { shape, rate }
    }

    /// Returns the quantile *x* such that [ccdf]\(*x*\) = *q*.
    ///
    /// CDFLIB's `cdfgam` with `which = 2`, with *p* = 1 − *q*, so that a
    /// tiny *q* keeps its precision. The quantile does not come from CDFLIB's
    /// `gamma_inc_inv`, which fails for a tiny probability: its relative error
    /// is at most about 2·10⁻¹³, and it is 0 where the answer underflows, as for
    /// shape 10⁻³, rate 1 and *q* = 1 − 2⁻⁵³.
    ///
    /// [ccdf]: crate::traits::ContinuousCdf::ccdf
    #[inline]
    pub fn inverse_ccdf(&self, q: f64) -> Result<f64, GammaError> {
        check_q(q)?;
        // Rust only: exact endpoints.
        if q == 1.0 {
            return Ok(0.0);
        }
        if q == 0.0 {
            return Ok(f64::INFINITY);
        }
        // CDFLIB calls gamma_inc_inv (cdflib.f90:5114-5124), which gives up below
        // 2.2e-298.
        Ok(gamma_quantile(self.shape, 1.0 - q, q) / self.rate)
    }
}

impl ContinuousCdf for Gamma {
    type Error = GammaError;

    /// CDFLIB's `cdfgam` with `which = 1`.
    ///
    /// Where CDFLIB's [`gamma_inc`] loses digits, for shapes ≥ 1000 and results
    /// below 10⁻²⁰⁰, the result comes from an integral that does not.
    ///
    /// The result is 0 where *β*·*x* underflows to 0, even if the true value is
    /// far from 0: with shape 10⁻³ and rate 10⁻²⁰⁰, cdf(10⁻²⁰⁰) is 0 instead
    /// of 0.398.
    ///
    /// [`gamma_inc`]: crate::special::gamma_inc
    #[inline]
    fn cdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x.
        if x.is_nan() {
            return f64::NAN;
        }
        // Rust only: no status -4 for x < 0 (cdflib.f90:5043-5054); cumgam
        // returns (0, 1) there.
        // Calculate P and Q.
        // cdflib.f90:5102-5110. F90 sets status 10 for the error value of
        // gamma_inc by testing porq, which is not set when which = 1.
        let xscale = x * self.rate;
        // Rust only: exact endpoint where xscale is +inf, for which cumgam
        // gives NaN; this includes x = +inf.
        if xscale == f64::INFINITY {
            return 1.0;
        }
        // Rust only: cumgam, but where gamma_inc loses digits or fails.
        gamma_tail(self.shape, xscale, false)
    }

    /// CDFLIB's `cdfgam` with `which = 1`.
    ///
    /// The tail is computed like that of [`cdf`], and it is 1 where *β*·*x*
    /// underflows to 0.
    ///
    /// [`cdf`]: ContinuousCdf::cdf
    #[inline]
    fn ccdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x.
        if x.is_nan() {
            return f64::NAN;
        }
        // Rust only: no status -4 for x < 0 (cdflib.f90:5043-5054); cumgam
        // returns (0, 1) there.
        // Calculate P and Q.
        // cdflib.f90:5102-5110. F90 sets status 10 for the error value of
        // gamma_inc by testing porq, which is not set when which = 1.
        let xscale = x * self.rate;
        // Rust only: exact endpoint where xscale is +inf, for which cumgam
        // gives NaN; this includes x = +inf.
        if xscale == f64::INFINITY {
            return 0.0;
        }
        // Rust only: cumgam, but where gamma_inc loses digits or fails.
        gamma_tail(self.shape, xscale, true)
    }

    /// CDFLIB's `cdfgam` with `which = 2`, with *q* = 1 − *p*. The
    /// quantile is computed like that of [`inverse_ccdf`], and it is 0 where the
    /// answer underflows.
    ///
    /// [`inverse_ccdf`]: Gamma::inverse_ccdf
    #[inline]
    fn inverse_cdf(&self, p: f64) -> Result<f64, GammaError> {
        check_p(p)?;
        // Rust only: exact endpoints.
        if p == 0.0 {
            return Ok(0.0);
        }
        if p == 1.0 {
            return Ok(f64::INFINITY);
        }
        // CDFLIB calls gamma_inc_inv (cdflib.f90:5114-5124), which gives up below
        // 2.2e-298.
        Ok(gamma_quantile(self.shape, p, 1.0 - p) / self.rate)
    }
}

impl Continuous for Gamma {
    #[inline]
    fn pdf(&self, x: f64) -> f64 {
        if x < 0.0 {
            return 0.0;
        }
        let z = product((self.rate, 0.0), x);
        match gamma_density(self.shape, z, x) {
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
        // below would be inf - inf, or 0 * inf for shape = 1.
        if x == f64::INFINITY {
            return f64::NEG_INFINITY;
        }
        let z = product((self.rate, 0.0), x);
        if let Some((ln, factor)) = gamma_density(self.shape, z, x) {
            return factor.ln() + ln.0;
        }
        // ln f = shape·ln(rate) - ln Γ(shape) + (shape-1) ln x - rate·x; for
        // shape = 1 the term (shape-1) ln x is 0 at x = 0, where it would be
        // 0 · (-inf).
        let ln_x_term = if self.shape == 1.0 && x == 0.0 {
            0.0
        } else {
            (self.shape - 1.0) * x.ln()
        };
        self.shape * self.rate.ln() - gamma_log(self.shape) + ln_x_term - self.rate * x
    }
}
