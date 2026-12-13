//! D'Agostino's skewness test, copied unchanged so that it uses the
//! patched `Normal` (finding 009).

use crate::distribution::Normal;
use statrs::distribution::ContinuousCDF;
use statrs::stats_tests::skewtest::SkewTestError;
use statrs::stats_tests::{Alternative, NaNPolicy};

#[rustfmt::skip]
fn calc_root_b1(data: &[f64]) -> f64 {
    // Fisher's moment coefficient of skewness
    // https://en.wikipedia.org/wiki/Skewness#Definition
    let n = data.len() as f64;
    let mu = data.iter().sum::<f64>() / n;

    // NOTE: population not sample skewness
    (data.iter().map(|x_i| (x_i - mu).powi(3)).sum::<f64>() / n)
        / (data.iter().map(|x_i| (x_i - mu).powi(2)).sum::<f64>() / n).powf(1.5)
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
    let mut y = root_b1 * ((n + 1.0) * (n + 3.0) / (6.0 * (n - 2.0))).sqrt();
    let beta2_root_b1 = 3.0 * (n.powi(2) + 27.0 * n - 70.0) * (n + 1.0) * (n + 3.0)
        / ((n - 2.0) * (n + 5.0) * (n + 7.0) * (n + 9.0));
    let w_sq = -1.0 + (2.0 * (beta2_root_b1 - 1.0)).sqrt();
    let delta = 1.0 / (0.5 * w_sq.ln()).sqrt();
    let alpha = (2.0 / (w_sq - 1.0)).sqrt();
    // correction from scipy version to`match scipy example results
    if y == 0.0 {
        y = 1.0;
    }
    let zscore = delta * (y / alpha + ((y / alpha).powi(2) + 1.0).sqrt()).ln();

    let norm_dist = Normal::default();

    let pvalue = match alternative {
        Alternative::TwoSided => 2.0 * (1.0 - norm_dist.cdf(zscore.abs())),
        Alternative::Less => norm_dist.cdf(zscore),
        Alternative::Greater => 1.0 - norm_dist.cdf(zscore),
    };

    Ok((zscore, pvalue))
}
