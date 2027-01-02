//! Stand-ins for the unchanged private functions that the copied rank tests call. Most ask the release's own
//! tests.

pub(crate) mod wilcoxon;

pub(crate) use anofox_statistics::nonparametric::{
    rank, ConfidenceInterval, MannWhitneyResult, WilcoxonResult,
};

use crate::error::{Result, StatError};
use crate::parametric::Alternative;

/// An error if `data` holds a NaN.
pub(crate) fn ensure_no_nan(_name: &str, data: &[f64]) -> Result<()> {
    rank(data).map(|_| ())
}

/// An error if `value` is not finite.
pub(crate) fn ensure_finite_param(name: &str, value: f64) -> Result<()> {
    if value.is_finite() {
        return Ok(());
    }
    let message = format!("{name} must be finite, got {value}");
    Err(StatError::InvalidParameter(message))
}

/// The ranks of the values, and the sizes of the groups of equal ones.
pub(crate) fn rank_with_ties(data: &[f64]) -> Result<(Vec<f64>, Vec<usize>)> {
    let ranks = rank(data)?;
    let mut sorted = data.to_vec();
    sorted.sort_by(f64::total_cmp);
    let sizes = sorted.chunk_by(|a, b| a == b).map(<[f64]>::len).collect();
    Ok((ranks, sizes))
}

/// Whether the release takes the exact distribution of U for samples of these sizes.
pub(crate) fn mann_whitney_exact_feasible(nx: usize, ny: usize) -> bool {
    nx * ny <= 10_000
}

/// Whether the release takes the exact distribution of V for so many differences.
pub(crate) fn wilcoxon_exact_feasible(n: usize) -> bool {
    n <= 300
}

/// The release's exact p-value, for samples without ties that have this U.
pub(crate) fn mann_whitney_exact_p(nx: usize, ny: usize, u: f64, alternative: &Alternative) -> f64 {
    // Each x lies above as many of the y = 1/2, 3/2, ... as are still to be counted.
    let y: Vec<f64> = (0..ny).map(|j| j as f64 + 0.5).collect();
    let mut left = u;
    let x: Vec<f64> = (0..nx)
        .map(|i| {
            let above = left.min(ny as f64);
            left -= above;
            above - 0.25 * (i + 1) as f64 / nx as f64
        })
        .collect();
    let test = anofox_statistics::mann_whitney_u(&x, &y, *alternative, false, true, None, None);
    test.map_or(f64::NAN, |r| r.p_value)
}

/// The release's exact p-value, for the differences +-1, +-2, ..., +-n that have this V.
pub(crate) fn wilcoxon_exact_p(n: usize, v: f64, alternative: &Alternative) -> f64 {
    let mut left = v;
    let d: Vec<f64> = (1..=n)
        .rev()
        .map(|rank| {
            let rank = rank as f64;
            if rank <= left {
                left -= rank;
                rank
            } else {
                -rank
            }
        })
        .collect();
    let zeros = vec![0.0; n];
    let test =
        anofox_statistics::wilcoxon_signed_rank(&d, &zeros, *alternative, false, true, None, None);
    test.map_or(f64::NAN, |r| r.p_value)
}

/// An estimate and an interval that the release gave.
fn given(estimate: Option<f64>, interval: Option<ConfidenceInterval>) -> (f64, ConfidenceInterval) {
    estimate.zip(interval).expect("a level was given")
}

/// The release's estimate of the shift and its interval.
pub(crate) fn mann_whitney_estimate_ci(
    x: &[f64],
    y: &[f64],
    level: f64,
    alternative: Alternative,
    correction: bool,
    exact: bool,
) -> (f64, ConfidenceInterval) {
    let level = Some(level);
    let r = anofox_statistics::mann_whitney_u(x, y, alternative, correction, exact, level, None)
        .expect("samples that were tested");
    given(r.estimate, r.conf_int)
}

/// The release's estimate of the median difference and its interval.
pub(crate) fn wilcoxon_estimate_ci(
    d: &[f64],
    level: f64,
    alternative: Alternative,
    correction: bool,
    exact: bool,
) -> (f64, ConfidenceInterval) {
    let (level, zeros) = (Some(level), vec![0.0; d.len()]);
    let r = anofox_statistics::wilcoxon_signed_rank(
        d,
        &zeros,
        alternative,
        correction,
        exact,
        level,
        None,
    )
    .expect("differences that were tested");
    given(r.estimate, r.conf_int)
}

#[cfg(test)]
mod tests {
    use super::ensure_no_nan;

    #[test]
    fn a_nan_is_an_error() {
        assert!(ensure_no_nan("x", &[1.0, f64::INFINITY]).is_ok());
        assert!(ensure_no_nan("x", &[1.0, f64::NAN]).is_err());
    }
}
