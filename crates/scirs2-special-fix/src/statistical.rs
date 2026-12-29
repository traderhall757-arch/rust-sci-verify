//! `scirs2_special`'s logarithm of a sum of exponentials.

use scirs2_core::ndarray::ArrayView1;
use scirs2_special::{SpecialError, SpecialResult};

/// Computes the LogSumExp function for numerical stability.
///
/// The LogSumExp function is defined as LSE(x) = log(Σ_i exp(x_i)).
/// This is computed in a numerically stable way by factoring out the maximum value.
/// This function is useful for avoiding overflow in probabilistic computations.
///
/// # Arguments
///
/// * `x` - Input array
///
/// # Returns
///
/// * `SpecialResult<f64>` - The LogSumExp value
#[rustfmt::skip]
pub fn logsumexp(x: ArrayView1<f64>) -> SpecialResult<f64> {
    if x.is_empty() {
        return Err(SpecialError::DomainError(
            "Input array cannot be empty".to_string(),
        ));
    }

    // Find maximum for numerical stability
    let xmax = x.fold(f64::NEG_INFINITY, |acc, &val| acc.max(val));

    // Handle case where all values are -infinity
    if xmax == f64::NEG_INFINITY {
        return Ok(f64::NEG_INFINITY);
    }

    // Handle case where maximum is +infinity
    if xmax == f64::INFINITY {
        return Ok(f64::INFINITY);
    }

    // Compute sum(exp(x_i - xmax)) without the maximum's own term, which is 1
    let largest = x.iter().position(|&val| val == xmax);
    let sum_exp: f64 = x
        .iter()
        .enumerate()
        .filter(|&(i, _)| Some(i) != largest)
        .map(|(_, &val)| (val - xmax).exp())
        .sum();

    // Return log(1 + sum_exp) + xmax
    Ok(sum_exp.ln_1p() + xmax)
}
