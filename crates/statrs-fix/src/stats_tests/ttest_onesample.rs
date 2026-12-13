//! The one-sample t-test with p-values from `sf` (finding 026), through the
//! patched `StudentsT` (patch 0003), as in the patched statrs.

use crate::distribution::StudentsT;
use statrs::distribution::ContinuousCDF;
use statrs::stats_tests::ttest_onesample::TTestOneSampleError;
use statrs::stats_tests::{Alternative, NaNPolicy};

/// The one-sample t-test of the mean of `a` against `popmean`: the
/// statistic and the p-value.
#[rustfmt::skip]
pub fn ttest_onesample(
    mut a: Vec<f64>,
    popmean: f64,
    alternative: Alternative,
    nan_policy: NaNPolicy,
) -> Result<(f64, f64), TTestOneSampleError> {
    let has_nans = a.iter().any(|x| x.is_nan());
    if has_nans {
        match nan_policy {
            NaNPolicy::Propogate => {
                return Ok((f64::NAN, f64::NAN));
            }
            NaNPolicy::Error => {
                return Err(TTestOneSampleError::SampleContainsNaN);
            }
            NaNPolicy::Emit => {
                a = a.into_iter().filter(|x| !x.is_nan()).collect::<Vec<_>>();
            }
        }
    }

    let n = a.len();
    if n < 2 {
        return Err(TTestOneSampleError::SampleTooSmall);
    }
    let samplemean = a.iter().sum::<f64>() / (n as f64);
    let df = (n - 1) as f64;
    let s = a.iter().map(|x| (x - samplemean).powi(2)).sum::<f64>() / df;
    let se = (s / n as f64).sqrt();

    let tstat = (samplemean - popmean) / se;

    let t_dist =
        StudentsT::new(0.0, 1.0, df).expect("df should always be non NaN and greater than 0");

    // Upper tails from `sf`: `1.0 - cdf` keeps the cdf's rounding error of up
    // to 1.1e-16 and is 0 for p-values below that.
    let pvalue = match alternative {
        Alternative::TwoSided => 2.0 * t_dist.sf(tstat.abs()),
        Alternative::Less => t_dist.cdf(tstat),
        Alternative::Greater => t_dist.sf(tstat),
    };

    Ok((tstat, pvalue))
}
