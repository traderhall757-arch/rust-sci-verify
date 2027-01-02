//! Chi-square tests for categorical data.

use crate::categorical::{
    expected_frequencies, marginals, validate_contingency_table, ChiSquareResult,
};
use crate::error::{Result, StatError};
use crate::utils::dist::chisq_sf;

/// Pearson's chi-square test of independence for contingency tables.
///
/// Tests the null hypothesis that the row and column variables are independent.
///
/// # Arguments
/// * `observed` - Contingency table as a 2D vector of observed counts
/// * `correction` - Apply Yates' continuity correction (only for 2x2 tables)
///
/// # Returns
/// * `ChiSquareResult` containing the test statistic, df, p-value, and expected frequencies
///
/// With an empty row or column the test is undefined, and the statistic, the p-value and the
/// residuals there are NaN, as in R.
///
/// # Examples
/// ```
/// use anofox_statistics::categorical::chisq_test;
///
/// // 2x2 contingency table
/// let observed = vec![
///     vec![10, 20],
///     vec![15, 25],
/// ];
///
/// let result = chisq_test(&observed, false).unwrap();
/// println!("Chi-square = {:.4}", result.statistic);
/// println!("p-value = {:.4}", result.p_value);
/// ```
///
/// # R equivalent
/// `chisq.test(matrix, correct = FALSE)`
pub fn chisq_test(observed: &[Vec<usize>], correction: bool) -> Result<ChiSquareResult> {
    let (n_rows, n_cols) = validate_contingency_table(observed)?;

    // Need at least 2x2 table
    if n_rows < 2 || n_cols < 2 {
        return Err(StatError::InvalidParameter(
            "Contingency table must have at least 2 rows and 2 columns".to_string(),
        ));
    }

    let expected = expected_frequencies(observed);

    // Check for expected frequencies < 5 (warning in R)
    // We'll still compute but this affects validity

    // Degrees of freedom: (r-1)(c-1)
    let df = ((n_rows - 1) * (n_cols - 1)) as f64;

    // Compute chi-square statistic
    let apply_yates = correction && n_rows == 2 && n_cols == 2;
    let (rows, columns, total) = marginals(observed);
    let total = total as u128;
    let mut chi_sq = 0.0;
    let mut residuals = vec![vec![0.0; n_cols]; n_rows];
    for i in 0..n_rows {
        for j in 0..n_cols {
            // O - E = (O N - R C) / N, where the numerator is a whole number: nothing is rounded
            // before the subtraction.
            let (o, e) = (
                observed[i][j] as u128 * total,
                rows[i] as u128 * columns[j] as u128,
            );
            let distance = o.abs_diff(e);
            let sign = if o < e { -1.0 } else { 1.0 };
            // 0 / 0, NaN, in an empty row or column, where the test is undefined
            let root = expected[i][j].sqrt();
            residuals[i][j] = sign * (distance as f64 / total as f64) / root;
            let corrected = if apply_yates {
                // Yates' continuity correction: |O - E| - min(0.5, |O - E|)
                (2 * distance).saturating_sub(total) as f64 / 2.0
            } else {
                distance as f64
            };
            let term = corrected / total as f64 / root;
            chi_sq += term * term;
        }
    }

    // Compute p-value
    let p_value = chisq_sf(chi_sq, df);

    let method = if apply_yates {
        "Pearson's Chi-squared test with Yates' continuity correction".to_string()
    } else {
        "Pearson's Chi-squared test".to_string()
    };

    Ok(ChiSquareResult {
        statistic: chi_sq,
        df,
        p_value,
        expected,
        residuals: Some(residuals),
        method,
    })
}
