//! Kendall's tau correlation coefficient.

use crate::correlation::{
    count_pairs, count_unique, tie_sums, validate_correlation_input, CorrelationMethod,
    CorrelationResult, KendallVariant,
};
use crate::error::Result;
use crate::utils::dist::normal_tail;

/// Compute Kendall's tau correlation coefficient with significance test.
///
/// Kendall's tau measures the strength of association between two variables
/// based on concordant and discordant pairs. It's particularly useful for
/// small samples and ordinal data.
///
/// # Variants
/// - `TauA`: Simple ratio, no tie adjustment: (C - D) / (n*(n-1)/2)
/// - `TauB`: Tie-adjusted (default, matches R): (C - D) / sqrt((C+D+Tx)(C+D+Ty))
/// - `TauC`: Stuart's tau-c: 2(C - D) / (n² * (m-1)/m) where m = min(rows, cols)
///
/// # Arguments
/// * `x` - First variable (must have at least 3 observations)
/// * `y` - Second variable (same length as x)
/// * `variant` - Which variant of tau to compute
///
/// # Returns
/// * `CorrelationResult` containing the correlation coefficient, z-statistic,
///   p-value (using normal approximation)
///
/// # Examples
/// ```
/// use anofox_statistics::correlation::{kendall, KendallVariant};
///
/// let x = vec![1.0, 2.0, 3.0, 4.0, 5.0];
/// let y = vec![5.0, 6.0, 7.0, 8.0, 7.0];
///
/// let result = kendall(&x, &y, KendallVariant::TauB).unwrap();
/// println!("Kendall tau = {:.4}", result.estimate);
/// println!("p-value = {:.4}", result.p_value);
/// ```
///
/// If all values of `x` or of `y` are equal, the test is undefined: `statistic` and `p_value` are
/// NaN, and so is `estimate` but for tau-a, which is 0.
///
/// # R equivalent
/// `cor.test(x, y, method = "kendall")` (uses tau-b)
///
/// # Complexity
/// O(n log n) time and O(n) memory: concordant/discordant/tied pair counts
/// use Knight's (1966) merge-sort algorithm, exact with ties.
pub fn kendall(x: &[f64], y: &[f64], variant: KendallVariant) -> Result<CorrelationResult> {
    let n = validate_correlation_input(x, y)?;

    // Count concordant, discordant, and tied pairs
    let (concordant, discordant, ties_x, ties_y, _ties_xy) = count_pairs(x, y);

    // Total number of pairs
    let n_pairs = (n * (n - 1)) / 2;

    // Compute tau based on variant
    let tau = match variant {
        KendallVariant::TauA => {
            // Tau-a: simple ratio
            (concordant as f64 - discordant as f64) / n_pairs as f64
        }
        KendallVariant::TauB => {
            // Tau-b: tie-adjusted (matches R)
            let c_minus_d = concordant as f64 - discordant as f64;
            let denom1 = n_pairs as f64 - ties_x as f64;
            let denom2 = n_pairs as f64 - ties_y as f64;

            // 0 / 0 for a constant sample
            c_minus_d / (denom1 * denom2).sqrt()
        }
        KendallVariant::TauC => {
            // Tau-c: Stuart's tau-c
            // For continuous data, we use the number of unique values
            let unique_x = count_unique(x);
            let unique_y = count_unique(y);
            let m = unique_x.min(unique_y);

            // 0 / 0 for a constant sample
            let c_minus_d = concordant as f64 - discordant as f64;
            2.0 * c_minus_d * m as f64 / ((n * n * (m - 1)) as f64)
        }
    };

    // Clamp tau to [-1, 1]
    let tau = tau.clamp(-1.0, 1.0);

    // Compute z-statistic and p-value using normal approximation
    // Variance formula for tau-b (R's method):
    // var(tau) = (4n + 10) / (9n(n-1)) for no ties
    // With ties, use more complex formula

    let constant = ties_x == n_pairs || ties_y == n_pairs;
    let (z_stat, p_value) = if constant {
        // S and its variance are 0
        (f64::NAN, f64::NAN)
    } else {
        compute_kendall_significance(x, y, n, concordant, discordant)
    };

    Ok(CorrelationResult {
        estimate: tau,
        statistic: z_stat,
        df: None, // Kendall uses normal approximation, no df
        p_value,
        conf_int: None, // CI for Kendall is complex, not commonly provided
        method: CorrelationMethod::Kendall,
        n,
    })
}

/// Compute z-statistic and p-value for Kendall's tau using normal approximation.
fn compute_kendall_significance(
    x: &[f64],
    y: &[f64],
    n: usize,
    concordant: usize,
    discordant: usize,
) -> (f64, f64) {
    let n_f = n as f64;

    // S = concordant - discordant
    let s = concordant as f64 - discordant as f64;

    // Tie-corrected variance of S (Kendall 1970; identical to R's
    // cor.test(method = "kendall", exact = FALSE)):
    //   var(S) = (v0 - vt - vu) / 18
    //          + v1 / (2 n (n-1))
    //          + v2 / (9 n (n-1) (n-2))
    // with, over tie groups of size t (in x) and u (in y):
    //   v0 = n(n-1)(2n+5), vt = sum t(t-1)(2t+5), vu = sum u(u-1)(2u+5)
    //   v1 = sum t(t-1) * sum u(u-1)
    //   v2 = sum t(t-1)(t-2) * sum u(u-1)(u-2)
    let (vt, sx1, sx2) = tie_sums(x);
    let (vu, sy1, sy2) = tie_sums(y);
    let v0 = n_f * (n_f - 1.0) * (2.0 * n_f + 5.0);
    let mut variance = (v0 - vt - vu) / 18.0;
    if n > 1 {
        variance += sx1 * sy1 / (2.0 * n_f * (n_f - 1.0));
    }
    if n > 2 {
        variance += sx2 * sy2 / (9.0 * n_f * (n_f - 1.0) * (n_f - 2.0));
    }

    // Z-statistic and two-sided p-value using normal approximation
    let z_stat = s / variance.sqrt();
    (z_stat, 2.0 * normal_tail(z_stat.abs()))
}
