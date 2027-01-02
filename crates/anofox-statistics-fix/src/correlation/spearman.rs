//! Spearman's rank correlation coefficient.

use crate::correlation::{
    coefficient_result, validate_correlation_input, CorrelationMethod, CorrelationResult,
};
use crate::error::Result;
use crate::nonparametric::rank;
use crate::utils::centered;

/// Compute Spearman's rank correlation coefficient with significance test.
///
/// Spearman's rho is the Pearson correlation of the ranks. It measures
/// monotonic relationships and is robust to outliers.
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
/// use anofox_statistics::correlation::spearman;
///
/// let x = vec![1.0, 2.0, 3.0, 4.0, 5.0];
/// let y = vec![5.0, 6.0, 7.0, 8.0, 7.0];
///
/// let result = spearman(&x, &y, Some(0.95)).unwrap();
/// println!("Spearman rho = {:.4}", result.estimate);
/// println!("p-value = {:.4}", result.p_value);
/// ```
///
/// If all values of `x` or of `y` are equal, the correlation is undefined and `estimate`,
/// `statistic` and `p_value` are NaN with `conf_int = None`.
///
/// # R equivalent
/// `cor.test(x, y, method = "spearman")`
pub fn spearman(x: &[f64], y: &[f64], conf_level: Option<f64>) -> Result<CorrelationResult> {
    let n = validate_correlation_input(x, y)?;

    // Compute ranks
    let ranks_x = rank(x)?;
    let ranks_y = rank(y)?;

    // Compute Pearson correlation of ranks
    let coefficient = centered::correlation(&ranks_x, &ranks_y);
    Ok(coefficient_result(
        coefficient,
        n,
        conf_level,
        CorrelationMethod::Spearman,
    ))
}
