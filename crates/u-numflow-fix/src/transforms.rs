//! The Box-Cox transform and its inverse.

use u_numflow::transforms::TransformError;

/// Below this |λ| the transform is the logarithm to all digits, and its inverse
/// the exponential: the next term of the series is `λ·(ln y)²/2`, and no
/// `|ln y|` is above 745. Above it `λ·ln y` is no subnormal number.
const LOG_LAMBDA: f64 = 1e-25;

/// `expm1(λx)/λ`, the transform of `y` with `x = ln y`; `x` for λ = 0.
fn box_cox_of_log(x: f64, lambda: f64) -> f64 {
    if lambda.abs() < LOG_LAMBDA {
        x
    } else {
        (lambda * x).exp_m1() / lambda
    }
}

fn validate_positive_slice(y: &[f64]) -> Result<(), TransformError> {
    if y.len() < 2 {
        return Err(TransformError::InsufficientData {
            min: 2,
            got: y.len(),
        });
    }
    if let Some(index) = y.iter().position(|v| !v.is_finite()) {
        return Err(TransformError::NonFiniteData { index });
    }
    if let Some(index) = y.iter().position(|&v| v <= 0.0) {
        return Err(TransformError::NonPositiveData {
            index,
            value: y[index],
        });
    }
    Ok(())
}

/// Apply the Box-Cox power transformation to positive data.
///
/// For each element `yᵢ > 0`:
///
/// ```text
/// y(λ) = ln(y)           when λ = 0
///         (y^λ - 1) / λ   otherwise
/// ```
///
/// # Errors
/// - [`TransformError::InsufficientData`] — fewer than 2 data points
/// - [`TransformError::NonPositiveData`]  — any element ≤ 0
/// - [`TransformError::NonFiniteData`]    — any element is NaN or infinite
/// - [`TransformError::InvalidTransform`] — a result is not finite (`y^λ`
///   overflows, or `lambda` is not finite); the mirror of
///   [`inverse_box_cox`]'s `InvalidInverse`
///
/// # Examples
/// ```
/// use u_numflow_fix::transforms::box_cox;
///
/// let y = vec![1.0, std::f64::consts::E];
/// let y_t = box_cox(&y, 0.0).unwrap();
/// assert!((y_t[0] - 0.0).abs() < 1e-10);
/// assert!((y_t[1] - 1.0).abs() < 1e-9);
/// ```
pub fn box_cox(y: &[f64], lambda: f64) -> Result<Vec<f64>, TransformError> {
    validate_positive_slice(y)?;
    // `expm1(λ·ln y)` rather than `y^λ - 1`: the two agree mathematically, and
    // the second loses the whole result to cancellation whenever `y^λ` is near
    // 1 (a λ near zero, or a `y` near one).
    let result: Vec<f64> = y.iter().map(|&v| box_cox_of_log(v.ln(), lambda)).collect();
    if result.iter().any(|v| !v.is_finite()) {
        return Err(TransformError::InvalidTransform);
    }
    Ok(result)
}

/// Invert a Box-Cox transformation.
///
/// For each transformed element `y_tᵢ`:
///
/// ```text
/// y = exp(y_t)                  when λ = 0
///     (y_t · λ + 1)^(1/λ)      otherwise
/// ```
///
/// Accepts slices of any length, including empty. Unlike [`box_cox`], no
/// minimum length is required. An empty slice returns an empty `Vec` silently.
///
/// # Errors
/// - [`TransformError::InvalidInverse`] — any result is non-finite
///
/// # Examples
/// ```
/// use u_numflow_fix::transforms::{box_cox, inverse_box_cox};
///
/// let y = vec![2.0, 5.0, 10.0];
/// let y_t = box_cox(&y, 1.0).unwrap();
/// let y_rec = inverse_box_cox(&y_t, 1.0).unwrap();
/// for (a, b) in y.iter().zip(y_rec.iter()) {
///     assert!((a - b).abs() < 1e-9);
/// }
/// ```
pub fn inverse_box_cox(y_t: &[f64], lambda: f64) -> Result<Vec<f64>, TransformError> {
    // `exp(ln1p(λ·y_t)/λ)` rather than `(λ·y_t + 1)^(1/λ)`: rounding the sum costs
    // digits for a small λ·y_t, and the power multiplies that loss by 1/λ.
    let inverse = |v: f64| {
        if lambda.abs() < LOG_LAMBDA {
            v.exp()
        } else {
            ((lambda * v).ln_1p() / lambda).exp()
        }
    };
    let result: Vec<f64> = y_t.iter().map(|&v| inverse(v)).collect();
    if result.iter().any(|v| !v.is_finite()) {
        return Err(TransformError::InvalidInverse);
    }
    Ok(result)
}
