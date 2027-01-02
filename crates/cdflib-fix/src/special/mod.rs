//! What the copied items use of the release's special functions, and its square.

pub(crate) use cdflib::special::{beta_inc, beta_log, cumnor, dinvnr, gamma_log, try_gamma_inc};

/// Returns *x*², the F90 `x**2`, which gfortran computes as the product
/// `x * x`.
#[inline]
pub(crate) fn pow2(x: f64) -> f64 {
    x * x
}
