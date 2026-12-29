//! `scirs2_special`'s Box-Cox transformation and its inverse.

use scirs2_core::numeric::{Float, FromPrimitive};
use scirs2_core::validation::{check_finite, check_positive};
use scirs2_special::{SpecialError, SpecialResult};
use std::fmt::{Debug, Display};

/// Box-Cox transformation
///
/// Applies the Box-Cox power transformation:
/// - For λ ≠ 0: (x^λ - 1) / λ
/// - For λ = 0: log(x)
///
/// # Arguments
/// * `x` - Input value (must be positive)
/// * `lmbda` - Transformation parameter λ
///
/// # Returns
/// Transformed value
#[rustfmt::skip]
pub fn boxcox<T>(x: T, lmbda: T) -> SpecialResult<T>
where
    T: Float + FromPrimitive + Display + Copy + Debug,
{
    check_positive(x, "x")?;
    check_finite(x, "x value")?;
    check_finite(lmbda, "lmbda value")?;

    let one = T::one();
    let logarithm = x.ln();
    let exponent = lmbda * logarithm;

    if exponent.abs() < T::from_f64(1e-9).expect("Operation failed") {
        // (e^u - 1) / λ for small u = λ ln x; this holds for λ = 0 too
        let half = T::from_f64(0.5).expect("Operation failed");
        Ok(logarithm * (one + half * exponent))
    } else if exponent.abs() < one {
        // The power is close to 1.
        Ok(exponent.exp_m1() / lmbda)
    } else {
        Ok((x.powf(lmbda) - one) / lmbda)
    }
}

/// Inverse Box-Cox transformation
///
/// Computes the inverse of the Box-Cox transformation:
/// - For λ ≠ 0: (λ*y + 1)^(1/λ)
/// - For λ = 0: exp(y)
///
/// # Arguments
/// * `y` - Transformed value
/// * `lmbda` - Transformation parameter λ
#[rustfmt::skip]
pub fn inv_boxcox<T>(y: T, lmbda: T) -> SpecialResult<T>
where
    T: Float + FromPrimitive + Display + Copy + Debug,
{
    check_finite(y, "y value")?;
    check_finite(lmbda, "lmbda value")?;

    let one = T::one();
    let product = lmbda * y;

    if product <= -one {
        return Err(SpecialError::DomainError(
            "Invalid argument for inverse transformation".to_string(),
        ));
    }

    if product.abs() < T::from_f64(1e-9).expect("Operation failed") {
        // (1 + u)^(1/λ) = e^(ln(1 + u) / λ) for small u = λy; this holds for λ = 0 too
        let half = T::from_f64(0.5).expect("Operation failed");
        Ok((y * (one - half * product)).exp())
    } else {
        Ok((product.ln_1p() / lmbda).exp())
    }
}
