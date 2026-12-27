//! The Anderson-Darling test with the logarithm of the survival function in place of
//! `ln(1 - cdf)` (finding 055).

use crate::distribution::ContinuousCDF;
use crate::distribution::internal::two_sum;
use statrs::stats_tests::anderson_darling::AndersonDarlingError;

/// The Anderson-Darling statistic of `f_obs` against `dist`, and its p-value by D'Agostino and
/// Stephens's formula, which is unchanged.
#[rustfmt::skip]
pub fn anderson_darling<T: ContinuousCDF<f64, f64>>(
    f_obs: &[f64],
    dist: &T,
) -> Result<(f64, f64), AndersonDarlingError> {
    let n = f_obs.len();
    if n == 0 {
        return Err(AndersonDarlingError::SampleSizeInvalid);
    }
    let mut f_obs = f_obs.to_vec();
    f_obs.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());

    let n_float = n as f64;
    // n^2 plus the sum of the weighted logarithms, which cancel to a number of the
    // size of n, so the rounding errors of the sum are kept. The logarithm of the
    // survival function is taken directly: 1 - cdf has no digits left far out in the
    // upper tail, and the survival function itself underflows further out.
    let (sum, rest) = (0..n)
        .map(|i| {
            (2.0 * (i + 1) as f64 - 1.0) * (dist.ln_cdf(f_obs[i]) + dist.ln_sf(f_obs[n - 1 - i]))
        })
        .fold((n_float * n_float, 0.0), |(sum, rest), term| {
            let (sum, err) = two_sum(sum, term);
            (sum, rest + err)
        });
    // An infinite sum has no rounding error.
    let sum = if sum.is_finite() { sum + rest } else { sum };
    let a_squared = -sum / n_float;
    let a_squared_adjusted = a_squared * (1.0 + (0.75 / n_float) + (2.25 / n_float.powi(2)));
    let p_value = if a_squared_adjusted >= 0.6 {
        (1.2937 - 5.709 * a_squared_adjusted + 0.0186 * a_squared_adjusted.powi(2)).exp()
    } else if a_squared_adjusted >= 0.34 {
        (0.9177 - 4.279 * a_squared_adjusted - 1.38 * a_squared_adjusted.powi(2)).exp()
    } else if a_squared_adjusted >= 0.2 {
        1.0 - (-8.318 + 42.796 * a_squared_adjusted - 59.938 * a_squared_adjusted.powi(2)).exp()
    } else {
        1.0 - (-13.436 + 101.14 * a_squared_adjusted - 223.73 * a_squared_adjusted.powi(2)).exp()
    };

    Ok((a_squared, p_value))
}
