//! `scirs2_stats::normalize_inplace` with the fix.

use crate::centered::{standardize, to_f64};
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::ArrayViewMut1;
use scirs2_core::numeric::{Float, NumCast};

/// In-place normalization (standardization) of data
///
/// This function normalizes data in-place to have zero mean and unit variance. Data of every size
/// and at every distance from 0 are taken; only constant data are an error.
///
/// # Arguments
///
/// * `data` - Mutable array to normalize
/// * `ddof` - Delta degrees of freedom for variance calculation
#[rustfmt::skip]
pub fn normalize_inplace<F>(data: &mut ArrayViewMut1<F>, ddof: usize) -> StatsResult<()>
where
    F: Float + NumCast + std::fmt::Display,
{
    if data.len() <= ddof {
        return Err(StatsError::InvalidArgument(
            "Not enough data points for the given degrees of freedom".to_string(),
        ));
    }
    let mut scores: Vec<f64> = data.iter().map(|&v| to_f64(v)).collect();

    if !standardize(&mut scores, ddof) {
        return Err(StatsError::InvalidArgument(
            "Cannot normalize data with zero variance".to_string(),
        ));
    }

    for (val, score) in data.iter_mut().zip(scores) {
        *val = F::from(score).unwrap_or_else(F::nan);
    }

    Ok(())
}
