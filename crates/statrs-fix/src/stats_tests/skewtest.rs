//! D'Agostino's skewness test with the skewness from sums in twice the working precision, a
//! statistic of 0 for symmetric samples and p-values from the survival function (finding 029).

use crate::distribution::{ContinuousCDF as _, Normal};
use crate::statistics::{Accumulate as _, OnlineSkewness};
use statrs::stats_tests::skewtest::SkewTestError;
use statrs::stats_tests::{Alternative, NaNPolicy};

#[rustfmt::skip]
fn calc_root_b1(data: &[f64]) -> f64 {
    // Fisher's moment coefficient of skewness
    // https://en.wikipedia.org/wiki/Skewness#Definition
    // NOTE: population not sample skewness. The accumulator keeps the sums in twice
    // the working precision: the cubes cancel where the skewness is close to 0.
    data.iter()
        .copied()
        .fold(OnlineSkewness::default(), OnlineSkewness::push)
        .skewness()
        .unwrap_or(f64::NAN)
}

/// D'Agostino's test of whether the skewness of `a` differs from a
/// normal distribution's: the statistic and the p-value.
#[rustfmt::skip]
pub fn skewtest(
    mut a: Vec<f64>,
    alternative: Alternative,
    nan_policy: NaNPolicy,
) -> Result<(f64, f64), SkewTestError> {
    let has_nans = a.iter().any(|x| x.is_nan());
    if has_nans {
        match nan_policy {
            NaNPolicy::Propogate => {
                return Ok((f64::NAN, f64::NAN));
            }
            NaNPolicy::Error => {
                return Err(SkewTestError::SampleContainsNaN);
            }
            NaNPolicy::Emit => {
                a = a.into_iter().filter(|x| !x.is_nan()).collect::<Vec<_>>();
            }
        }
    }

    let n = a.len();
    if n < 8 {
        return Err(SkewTestError::SampleTooSmall);
    }
    let n = n as f64;

    let root_b1 = calc_root_b1(&a);
    let y = root_b1 * ((n + 1.0) * (n + 3.0) / (6.0 * (n - 2.0))).sqrt();
    let beta2_root_b1 = 3.0 * (n.powi(2) + 27.0 * n - 70.0) * (n + 1.0) * (n + 3.0)
        / ((n - 2.0) * (n + 5.0) * (n + 7.0) * (n + 9.0));
    let w_sq = -1.0 + (2.0 * (beta2_root_b1 - 1.0)).sqrt();
    let delta = 1.0 / (0.5 * w_sq.ln()).sqrt();
    let alpha = (2.0 / (w_sq - 1.0)).sqrt();
    // ln(t + sqrt(t^2 + 1)), which is 0 for a symmetric sample. (SciPy takes y = 1
    // where y is 0.)
    let zscore = delta * (y / alpha).asinh();

    let norm_dist = Normal::default();

    let pvalue = match alternative {
        Alternative::TwoSided => 2.0 * norm_dist.sf(zscore.abs()),
        Alternative::Less => norm_dist.cdf(zscore),
        Alternative::Greater => norm_dist.sf(zscore),
    };

    Ok((zscore, pvalue))
}
