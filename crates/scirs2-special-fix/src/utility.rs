//! `scirs2_special`'s logistic function and its inverse.

use scirs2_core::numeric::{Float, FromPrimitive};
use scirs2_special::{SpecialError, SpecialResult};
use std::fmt::Debug;

/// Expit function (logistic function)
///
/// Computes the logistic function: expit(x) = 1 / (1 + exp(-x))
/// This is equivalent to the logistic function but follows SciPy naming convention.
///
/// # Arguments
/// * `x` - Input value
#[rustfmt::skip]
pub fn expit<T>(x: T) -> T
where
    T: Float + FromPrimitive + Copy,
{
    let one = T::one();
    if x < T::zero() {
        // e^-x overflows where the result is still above 0.
        let power = x.exp();
        power / (one + power)
    } else {
        one / (one + (-x).exp())
    }
}

/// Logit function (inverse of expit)
///
/// Computes the logit function: logit(p) = log(p / (1 - p))
/// This is the inverse of the expit function.
///
/// # Arguments
/// * `p` - Probability value in (0, 1)
///
/// # Returns
/// * `SpecialResult<T>` - The logit of p, or error if p is outside (0, 1)
#[rustfmt::skip]
pub fn logit<T>(p: T) -> SpecialResult<T>
where
    T: Float + FromPrimitive + Copy + Debug,
{
    let zero = T::zero();
    let one = T::one();

    if p <= zero || p >= one {
        return Err(SpecialError::ValueError(format!(
            "logit requires p in (0, 1), got {p:?}"
        )));
    }

    // Next to 1/2 the ratio is close to 1. Its distance from 1 has a numerator without rounding.
    let quarter = T::from_f64(0.25).expect("0.25 is a number of every float type");
    if p > quarter && p < one - quarter {
        Ok(((p + p - one) / (one - p)).ln_1p())
    } else {
        Ok((p / (one - p)).ln())
    }
}
