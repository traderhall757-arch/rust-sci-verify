//! The Normal distribution, with the items that the patch changes.

use crate::special::{cumnor, dinvnr};
use crate::tails::{gamma_tail, normal_deviate};
use crate::traits::ContinuousCdf;
use cdflib::NormalError;

/// Normal (Gaussian) distribution *N*(*μ*, *σ*²) with mean *μ* and standard
/// deviation *σ*.
///
/// The methods correspond to CDFLIB's `cdfnor` (cdflib.f90:5640):
/// `which = 1` is [`cdf`] / [`ccdf`], `which = 2` is [`inverse_cdf`] /
/// [`inverse_ccdf`], `which = 3` is [`search_mean`], `which = 4` is
/// [`search_sd`]. No search is involved: the inverses are closed forms
/// built on [`dinvnr`].
///
/// # Example
///
/// ```
/// use cdflib::Normal;
/// use cdflib::traits::ContinuousCdf;
///
/// let n = Normal::new(0.0, 1.0);
///
/// // Pr[X ≤ 1.96] ≈ 0.975
/// let p = n.cdf(1.96);
/// assert!((p - 0.9750021048517795).abs() < 1e-12);
///
/// // Standard normal quantile for 0.95
/// let x = n.inverse_cdf(0.95).unwrap();
/// assert!((x - 1.6448536269514722).abs() < 1e-12);
/// ```
///
/// [`cdf`]: ContinuousCdf::cdf
/// [`ccdf`]: ContinuousCdf::ccdf
/// [`inverse_cdf`]: ContinuousCdf::inverse_cdf
/// [`inverse_ccdf`]: Normal::inverse_ccdf
/// [`search_mean`]: Normal::search_mean
/// [`search_sd`]: Normal::search_sd
/// [`dinvnr`]: crate::special::dinvnr
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Normal {
    mean: f64,
    sd: f64,
}

/// The *z* with Φ(*z*) = *p* = 1 − *q*: [`dinvnr`], but where its absolute error of
/// 10⁻¹⁶ is large next to *z*, and for a subnormal probability, where [`cumnor`]
/// is 0. There *z*²/2 is a quantile of the Γ distribution with shape 1/2.
fn standard_quantile(p: f64, q: f64) -> f64 {
    if (f64::MIN_POSITIVE..=0.4).contains(&p.min(q)) {
        return dinvnr(p, q);
    }
    normal_deviate(p, q)
}

/// (Φ(*z*), 1 − Φ(*z*)): [`cumnor`], which gives 0 for a tail that is no normal
/// number, and there half the upper tail of *z*²/2, a Γ variable with shape 1/2.
fn standard_tails(z: f64) -> (f64, f64) {
    let (cum, ccum) = cumnor(z);
    if cum != 0.0 && ccum != 0.0 {
        return (cum, ccum);
    }
    let tail = 0.5 * gamma_tail(0.5, 0.5 * z * z, true);
    if z < 0.0 {
        (tail, 1.0)
    } else {
        (1.0, tail)
    }
}

// Unless P is to be computed, make sure it is legal.
// cdflib.f90:5785-5803 (status -2). Rust also rejects NaN.
#[inline]
fn check_p(p: f64) -> Result<(), NormalError> {
    if p < 0.0 || 1.0 < p || p.is_nan() {
        return Err(NormalError::PNotInRange(p));
    }
    Ok(())
}

// Unless Q is to be computed, make sure it is legal.
// cdflib.f90:5805-5823 (status -3). Rust also rejects NaN.
#[inline]
fn check_q(q: f64) -> Result<(), NormalError> {
    if q < 0.0 || 1.0 < q || q.is_nan() {
        return Err(NormalError::QNotInRange(q));
    }
    Ok(())
}

impl Normal {
    /// The distribution with these parameters. Stands in for the upstream constructor, which the patch does not
    /// change: the release checks the parameters, and panics if they are no distribution's.
    pub fn new(mean: f64, sd: f64) -> Self {
        let _ = cdflib::Normal::new(mean, sd);
        Normal { mean, sd }
    }

    // cdflib.f90:5850-5853. Rust only: where x - mean overflows, for which
    // the F90 z is ±inf and cumnor gives NaN, z is computed as
    // x/sd - mean/sd.
    #[inline]
    fn standardize(&self, x: f64) -> f64 {
        let diff = x - self.mean;
        if diff.is_infinite() {
            x / self.sd - self.mean / self.sd
        } else {
            diff / self.sd
        }
    }

    /// Returns the quantile *x* such that [ccdf]\(*x*\) = *q*.
    ///
    /// CDFLIB's `cdfnor` with `which = 2`, with *p* = 1 − *q*, so that a
    /// small right-tail probability *q* keeps its precision.
    ///
    /// For *q* above 0.4 and subnormal *q*, where [`dinvnr`] loses digits,
    /// it is computed from a quantile of the Γ distribution with shape 1/2.
    ///
    /// [ccdf]: crate::traits::ContinuousCdf::ccdf
    /// [`dinvnr`]: crate::special::dinvnr
    #[inline]
    pub fn inverse_ccdf(&self, q: f64) -> Result<f64, NormalError> {
        check_q(q)?;
        // Rust only: exact endpoints.
        if q == 0.0 {
            return Ok(f64::INFINITY);
        }
        if q == 1.0 {
            return Ok(f64::NEG_INFINITY);
        }
        let p = 1.0 - q;
        // Calculate X.
        // cdflib.f90:5857-5860
        let z = standard_quantile(p, q);
        let x = self.sd * z + self.mean;
        Ok(x)
    }
}

impl ContinuousCdf for Normal {
    type Error = NormalError;

    /// CDFLIB's `cdfnor` with `which = 1`.
    #[inline]
    fn cdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x.
        if x.is_nan() {
            return f64::NAN;
        }
        // Calculate P and Q.
        let z = self.standardize(x);
        // Rust only: exact endpoints where z * 16 overflows in cumnor
        // (cdflib.f90:7774), which then gives NaN; this includes x = ±inf.
        if (z * 16.0).is_infinite() {
            return if z < 0.0 { 0.0 } else { 1.0 };
        }
        let (cum, _ccum) = standard_tails(z);
        cum
    }

    /// CDFLIB's `cdfnor` with `which = 1`.
    #[inline]
    fn ccdf(&self, x: f64) -> f64 {
        // Rust only: NaN for a NaN x.
        if x.is_nan() {
            return f64::NAN;
        }
        // Calculate P and Q.
        let z = self.standardize(x);
        // Rust only: exact endpoints where z * 16 overflows in cumnor
        // (cdflib.f90:7774), which then gives NaN; this includes x = ±inf.
        if (z * 16.0).is_infinite() {
            return if z < 0.0 { 1.0 } else { 0.0 };
        }
        let (_cum, ccum) = standard_tails(z);
        ccum
    }

    /// CDFLIB's `cdfnor` with `which = 2`, with *q* = 1 − *p*.
    ///
    /// For *p* > 1/2, *q* = 1 − *p* is no finer than the spacing of the
    /// doubles near 1: for a small right-tail probability, call
    /// [`inverse_ccdf`] with *q*, which says how both are computed.
    ///
    /// [`inverse_ccdf`]: Normal::inverse_ccdf
    #[inline]
    fn inverse_cdf(&self, p: f64) -> Result<f64, NormalError> {
        check_p(p)?;
        // Rust only: exact endpoints.
        if p == 0.0 {
            return Ok(f64::NEG_INFINITY);
        }
        if p == 1.0 {
            return Ok(f64::INFINITY);
        }
        let q = 1.0 - p;
        // Calculate X.
        // cdflib.f90:5857-5860
        let z = standard_quantile(p, q);
        let x = self.sd * z + self.mean;
        Ok(x)
    }
}
