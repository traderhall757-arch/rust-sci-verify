//! The chi-square test with its p-value from `sf` (finding 027), on the
//! patched `ChiSquared`.

use crate::distribution::ChiSquared;
use crate::prec;
use statrs::distribution::ContinuousCDF;
use statrs::stats_tests::chisquare::ChiSquareTestError;

/// Pearson's chi-square goodness-of-fit test of the counts `f_obs`
/// against `f_exp` (equal frequencies if `None`) with `ddof` degrees of
/// freedom removed: the statistic and the p-value.
#[rustfmt::skip]
pub fn chisquare(
    f_obs: &[usize],
    f_exp: Option<&[f64]>,
    ddof: Option<usize>,
) -> Result<(f64, f64), ChiSquareTestError> {
    let n: usize = f_obs.len();
    if n <= 1 {
        return Err(ChiSquareTestError::FObsInvalid);
    }
    let stat = if let Some(f_exp) = f_exp {
        if f_exp.len() != n {
            return Err(ChiSquareTestError::FExpInvalid);
        }

        let mut total_samples = 0.0;
        let mut sum_expected = 0.0;

        let mut stat = 0.0;

        for (obs, exp) in f_obs.iter().zip(f_exp) {
            let obs = *obs as f64;

            stat += (obs - exp).powi(2) / exp;

            total_samples += obs;
            sum_expected += exp;
        }

        if !prec::relative_eq!(total_samples, sum_expected) {
            return Err(ChiSquareTestError::FExpInvalid);
        }

        stat
    } else {
        let total_samples: usize = f_obs.iter().sum();
        // Assume all frequencies are equally likely
        let exp = total_samples as f64 / n as f64;

        f_obs
            .iter()
            .map(|obs| *obs as f64)
            .map(|obs| (obs - exp).powi(2) / exp)
            .sum()
    };

    let ddof = match ddof {
        Some(ddof_to_validate) => {
            if ddof_to_validate >= (n - 1) {
                return Err(ChiSquareTestError::DdofInvalid);
            }
            ddof_to_validate
        }
        None => 0,
    };
    let dof = n - 1 - ddof;

    let chi_dist = ChiSquared::new(dof as f64).expect("ddof validity should already be checked");
    // The upper tail from `sf`: `1.0 - cdf` keeps the cdf's rounding error of
    // up to 1.1e-16 and is 0 for p-values below that.
    let pvalue = chi_dist.sf(stat);

    Ok((stat, pvalue))
}
