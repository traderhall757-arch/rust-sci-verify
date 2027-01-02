//! Pearson product-moment correlation coefficient.

use crate::correlation::{
    coefficient_result, validate_correlation_input, CorrelationMethod, CorrelationResult,
};
use crate::error::Result;
use crate::utils::centered;

/// Compute Pearson's product-moment correlation coefficient with significance test.
///
/// Tests the null hypothesis that the true correlation is zero using a t-test.
/// Confidence intervals are computed using Fisher's z-transformation.
///
/// # Arguments
/// * `x` - First variable (must have at least 3 observations)
/// * `y` - Second variable (same length as x)
/// * `conf_level` - Optional confidence level for CI (e.g., 0.95 for 95%)
///
/// # Returns
/// * `CorrelationResult` containing the correlation coefficient, t-statistic,
///   degrees of freedom, p-value, and optional confidence interval
///
/// # Examples
/// ```
/// use anofox_statistics::correlation::pearson;
///
/// let x = vec![1.0, 2.0, 3.0, 4.0, 5.0];
/// let y = vec![2.0, 4.0, 5.0, 4.0, 5.0];
///
/// let result = pearson(&x, &y, Some(0.95)).unwrap();
/// println!("Pearson r = {:.4}", result.estimate);
/// println!("p-value = {:.4}", result.p_value);
/// ```
///
/// If `x` or `y` is constant (zero variance) the correlation is undefined and
/// `estimate`, `statistic` and `p_value` are NaN with `conf_int = None`
/// (R returns `NA`, scipy `NaN`).
///
/// # R equivalent
/// `cor.test(x, y, method = "pearson")`
pub fn pearson(x: &[f64], y: &[f64], conf_level: Option<f64>) -> Result<CorrelationResult> {
    let n = validate_correlation_input(x, y)?;

    let coefficient = centered::correlation(x, y);
    Ok(coefficient_result(
        coefficient,
        n,
        conf_level,
        CorrelationMethod::Pearson,
    ))
}
