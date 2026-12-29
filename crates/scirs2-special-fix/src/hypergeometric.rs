//! `scirs2_special`'s hypergeometric function 2F1.

use crate::hyp2f1_kernel;
use scirs2_core::numeric::{Float, FromPrimitive};
use scirs2_special::{SpecialError, SpecialResult};
use std::fmt::Debug;
use std::ops::{AddAssign, MulAssign, SubAssign};

/// Gaussian (ordinary) hypergeometric function 2F1(a,b;c;z)
///
/// The Gaussian hypergeometric function is defined by the series:
/// 2F1(a,b;c;z) = ∑(k=0 to ∞) [(a)_k * (b)_k / ((c)_k * k!)] * z^k
///
/// where (x)_k is the Pochhammer symbol (rising factorial).
///
/// # Arguments
///
/// * `a` - First parameter
/// * `b` - Second parameter
/// * `c` - Third parameter (must not be zero or negative integer)
/// * `z` - Argument, at most 1 (or any if a or b is 0, −1, −2, ..., where the function is a polynomial)
///
/// # Returns
///
/// * Value of the Gaussian hypergeometric function 2F1(a,b;c;z)
#[rustfmt::skip]
pub fn hyp2f1<F>(a: F, b: F, c: F, z: F) -> SpecialResult<F>
where
    F: Float + FromPrimitive + Debug + AddAssign + MulAssign + SubAssign,
{
    if c == F::zero()
        || (c < F::zero() && c.to_f64().expect("test/example should not fail").fract() == 0.0)
    {
        return Err(SpecialError::DomainError(format!(
            "c must not be zero or negative integer, got {c:?}"
        )));
    }

    // Special cases
    if z == F::zero() {
        return Ok(F::one());
    }

    let double = |x: F| x.to_f64().unwrap_or(f64::NAN);
    let (a_f64, b_f64, c_f64, z_f64) = (double(a), double(b), double(c), double(z));
    if [a_f64, b_f64, c_f64, z_f64].iter().any(|x| x.is_nan()) {
        return Ok(F::nan());
    }

    let is_polynomial = [a_f64, b_f64].iter().any(|&x| x <= 0.0 && x.fract() == 0.0);
    if z >= F::one() && !is_polynomial {
        if z > F::one() {
            return Err(SpecialError::DomainError(format!(
                "2F1 is complex for z > 1, got z={z:?}"
            )));
        }
        // For z = 1, the series converges only if c > a + b
        if c <= a + b {
            return Err(SpecialError::DomainError(format!(
                "Series diverges at z=1 when c <= a + b, got a={a:?}, b={b:?}, c={c:?}"
            )));
        }
    }

    match hyp2f1_kernel::hyp2f1(a_f64, b_f64, c_f64, z_f64) {
        Some(value) => Ok(F::from(value).unwrap_or_else(F::nan)),
        None => Err(SpecialError::ConvergenceError(format!(
            "The terms of 2F1 cancel too far, or are too many, for a={a:?}, b={b:?}, c={c:?}, z={z:?}"
        ))),
    }
}
