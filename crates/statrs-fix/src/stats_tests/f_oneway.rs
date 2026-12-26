//! The one-way analysis of variance with sums of squared deviations in place of differences of
//! large sums, and the p-value from the survival function (finding 028).

use crate::distribution::FisherSnedecor;
use crate::distribution::internal::{sum_quotient, two_sum};
use crate::statistics::online::{add, unit_scale};
use statrs::distribution::ContinuousCDF as _;
use statrs::stats_tests::NaNPolicy;
use statrs::stats_tests::f_oneway::FOneWayTestError;

/// The sums of squares between and within the groups, both times the same power of two. Values
/// are taken relative to the first one; sums and means are kept in two doubles.
#[rustfmt::skip]
fn sums_of_squares(samples: &[Vec<f64>]) -> (f64, f64) {
    let largest = samples
        .iter()
        .flatten()
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    let scale = unit_scale(largest);
    let origin = samples[0][0] * scale;
    let deviation = |x: &f64| two_sum(x * scale, -origin);
    let minus = |(hi, lo): (f64, f64)| (-hi, -lo);

    let sums = samples.iter().map(|v| {
        let sum = v.iter().fold((0.0, 0.0), |sum, x| add(sum, deviation(x)));
        (sum, v.len() as f64)
    });
    let (total, n) = sums
        .clone()
        .fold(((0.0, 0.0), 0.0), |(total, n), (sum, n_i)| {
            (add(total, sum), n + n_i)
        });
    let mean = sum_quotient(total, (n, 0.0));

    let mut between = 0.0;
    let mut within = 0.0;
    for (v, (sum, n_i)) in samples.iter().zip(sums) {
        let group_mean = sum_quotient(sum, (n_i, 0.0));
        between += n_i * add(group_mean, minus(mean)).0.powi(2);
        for x in v {
            within += add(deviation(x), minus(group_mean)).0.powi(2);
        }
    }
    (between, within)
}

/// The F statistic of the groups `samples` and its p-value.
#[rustfmt::skip]
pub fn f_oneway(
    mut samples: Vec<Vec<f64>>,
    nan_policy: NaNPolicy,
) -> Result<(f64, f64), FOneWayTestError> {
    let k = samples.len();

    // initial input validation
    if k < 2 {
        return Err(FOneWayTestError::NotEnoughSamples);
    }

    let has_nans = samples.iter().flatten().any(|x| x.is_nan());
    if has_nans {
        match nan_policy {
            NaNPolicy::Propogate => {
                return Ok((f64::NAN, f64::NAN));
            }
            NaNPolicy::Error => {
                return Err(FOneWayTestError::SampleContainsNaN);
            }
            NaNPolicy::Emit => {
                samples = samples
                    .into_iter()
                    .map(|v| v.into_iter().filter(|x| !x.is_nan()).collect::<Vec<_>>())
                    .collect::<Vec<_>>();
            }
        }
    }

    // do remaining input validation after potential subset from Emit
    let n_i: Vec<usize> = samples.iter().map(|v| v.len()).collect();
    if !n_i.iter().all(|x| *x >= 1) || !n_i.iter().any(|x| *x >= 2) {
        return Err(FOneWayTestError::SampleTooSmall);
    }

    if samples.iter().any(|v| {
        if v.len() > 1 {
            let mut it = v.iter();
            let first = it.next().unwrap();
            it.all(|x| x == first)
        } else {
            false
        }
    }) {
        return Err(FOneWayTestError::SampleContainsSameConstants);
    }

    let n = n_i.iter().sum::<usize>();
    let (sst, sse) = sums_of_squares(&samples);
    let mst = sst / (k - 1) as f64;
    let mse = sse / (n - k) as f64;

    let fstat = mst / mse;

    // degrees of freedom for between groups (t) and within groups (e)
    let dft = (k - 1) as f64;
    let dfe = (n - k) as f64;
    // k >= 2 meaning dft = (k-1) > 0 or Err(NotEnoughSamples)
    // one group must be at least 2 and all other groups must be at least 1 or Err(SampleTooSmall)
    // meaning that the minimum value of n will always be at least one greater than k so dfe must
    // be > 0
    let f_dist = FisherSnedecor::new(dft, dfe).expect("degrees of freedom should always be >0 ");
    let pvalue = f_dist.sf(fstat);

    Ok((fstat, pvalue))
}
