//! The Kolmogorov-Smirnov tests: exact p-values as sums of what lies beyond the statistic, the
//! one-sided one without binomial coefficients that overflow, the limit distribution to full
//! accuracy, and two-sample statistics as fractions of whole numbers (findings 053 and 054).

use crate::distribution::ContinuousCDF;
use crate::distribution::internal::stirling_remainder;
use crate::function::gamma::rlog1_scaled;
use core::f64::consts::PI;
use core::iter::zip;
use num_traits::clamp;
use statrs::consts::SQRT_2PI;
use statrs::stats_tests::NaNPolicy;
use statrs::stats_tests::ks_test::KSTestError;

/// The one-sample methods, as `statrs::stats_tests::ks_test::KSOneSampleAlternativeMethod`; a copy,
/// because a `match` on that one has to have an arm for methods to come.
#[non_exhaustive]
#[rustfmt::skip]
pub enum KSOneSampleAlternativeMethod {
    /// uses [Birnbaum & Tingey (1951)](doi.org/10.1214/aoms/1177729550) to calculate the p-value
    /// for the one-sided hypothesis test.
    Less,
    /// uses [Birnbaum & Tingey (1951)](doi.org/10.1214/aoms/1177729550) to calculate the p-value
    /// for the one-sided hypothesis test.
    Greater,
    /// sums the exact p-value for the two-sided hypothesis test over the ways to reach the
    /// statistic (Durbin (1973)), so that small p-values are right too. This implementation can
    /// become slow for larger `n`s and will error with if there are ties in the input data or the
    /// input data is too large. The threshold for too large is data with length 170.
    TwoSidedExact,
    /// calculates an approximated p-value based on asymptotic approximation described in
    /// Kolmogorov (1933). The asymptotic approximation is commonly used in other languages when
    /// the exact form is not used.
    TwoSidedAsymptotic,
    /// calculates an approximated p-value based on 2 times the one sided p-value (same algorithm
    /// used for `Less` and `Greater` calculations).
    TwoSidedApproximate,
}

/// `P(D+ >= d)` for `n` values (Birnbaum & Tingey 1951), each term as a binomial probability in
/// Loader's form.
#[rustfmt::skip]
fn onesample_birnbaum_tingey_onesided_pvalue(d: f64, n: f64) -> f64 {
    if d <= 0.0 {
        return 1.0;
    }
    let nd = n * d;
    let mut sum = (n * (-d).ln_1p()).exp();
    let mut j = 1.0;
    while n - j > nd {
        let rest = n - j;
        // j ln(j / (n p)) + (n - j) ln((n - j) / (n - n p))
        let deviance =
            rlog1_scaled(j, nd, (nd / j).ln_1p()) + rlog1_scaled(rest, -nd, (-nd / rest).ln_1p());
        let remainders = stirling_remainder(n) - stirling_remainder(j) - stirling_remainder(rest);
        sum += nd / (nd + j) * (n / (j * rest)).sqrt() / SQRT_2PI * (remainders - deviance).exp();
        j += 1.0;
    }
    sum
}

/// `1 - K(d sqrt(n))` for Kolmogorov's limit distribution `K`, from the series that converges
/// fast (DLMF 20.7.32 below 1).
#[rustfmt::skip]
fn onesample_kolmogorov_twosided_pvalue(d: f64, n: f64) -> f64 {
    let square = d * d * n;
    // Every term of the second form is 0 there.
    if square < 0.0016 {
        return 1.0;
    }
    let (rate, sign) = if square < 1.0 {
        (PI * PI / (8.0 * square), 1.0)
    } else {
        (2.0 * square, -1.0)
    };
    let mut sum = 0.0;
    let mut k = 1.0;
    let mut weight = 1.0;
    loop {
        let factor: f64 = if square < 1.0 { 2.0 * k - 1.0 } else { k };
        let next = sum + weight * (-rate * factor * factor).exp();
        if next == sum || next.is_nan() {
            break;
        }
        sum = next;
        weight *= sign;
        k += 1.0;
    }
    if square < 1.0 {
        1.0 - SQRT_2PI / square.sqrt() * sum
    } else {
        2.0 * sum
    }
}

/// `P(D >= d)` for `n` values as a sum over the ways to reach `d` (after Durbin 1973).
#[rustfmt::skip]
fn onesample_durbin_twosided_pvalue(d: f64, n: usize) -> f64 {
    if d >= 0.5 {
        // Both one-sided distances cannot be as large as that.
        return 2.0 * onesample_birnbaum_tingey_onesided_pvalue(d, n as f64);
    }
    // The probabilities of 0 to `last` events at the rate `rate`.
    let poisson = |rate: f64, last: usize| {
        let mut term = (-rate).exp();
        let mut terms = vec![term; last + 1];
        for (count, slot) in terms.iter_mut().enumerate().skip(1) {
            term *= rate / count as f64;
            *slot = term;
        }
        terms
    };
    let nd = n as f64 * d;
    let whole = nd.floor() as usize;
    let part = nd.fract();
    // Each interval from u to u + 1 holds the time u + part of a lower limit and
    // the time u + 1 - part of an upper one: one at u + first, one at u + 1 - first.
    let first = part.min(1.0 - part);
    let lower_first = part <= 0.5;
    // More than 32 values in one step of a length of at most 1 have a share in the
    // sum that no digit shows, as many steps with a few more than usual get there far
    // more often.
    let jumps = n.min(32);
    let start = poisson(first, jumps);
    let steps = [
        poisson(2.0 * first, jumps),
        poisson(1.0 - 2.0 * first, jumps),
    ];

    // The probabilities of the counts inside the limits. At least `least` values must
    // have come by now and at most `most` may have.
    let mut inside = vec![0.0; n + 1];
    let mut next = inside.clone();
    inside[0] = 1.0;
    let (mut least, mut most) = (0, 0);
    let mut outside = 0.0;
    for u in 0..n {
        for second in [false, true] {
            let counts = least..=most;
            let is_lower = second != lower_first;
            most = (if second && is_lower { u + 1 } else { u } + whole).min(n);
            let time = if second { 1.0 - first } else { first };
            let end = poisson((n - u) as f64 - time, n - least);
            let step = if u == 0 && !second {
                &start
            } else {
                &steps[usize::from(second)]
            };
            next[least..=most].fill(0.0);
            for (from, &mass) in counts.clone().zip(&inside[counts]) {
                let last = jumps.min(n - from);
                let stay = last.min(most - from) + 1;
                for (slot, probability) in next[from..].iter_mut().zip(&step[..stay]) {
                    *slot += mass * probability;
                }
                let left: f64 = (stay..=last).map(|k| step[k] * end[n - from - k]).sum();
                outside += mass * left;
            }
            if is_lower && u >= whole {
                outside += next[least] * end[n - least];
                least += 1;
            }
            core::mem::swap(&mut inside, &mut next);
        }
    }
    outside / poisson(n as f64, n)[n]
}

/// The Kolmogorov-Smirnov test of `data` against `distribution`: the statistic and the p-value.
#[rustfmt::skip]
pub fn ks_onesample<T>(
    mut data: Vec<f64>,
    distribution: &T,
    method: KSOneSampleAlternativeMethod,
    nan_policy: NaNPolicy,
) -> Result<(f64, f64), KSTestError>
where
    T: ContinuousCDF<f64, f64>,
{
    let has_nans = data.iter().any(|x| x.is_nan());
    if has_nans {
        match nan_policy {
            NaNPolicy::Propogate => {
                return Ok((f64::NAN, f64::NAN));
            }
            NaNPolicy::Error => {
                return Err(KSTestError::SampleContainsNaN);
            }
            NaNPolicy::Emit => {
                data = data.into_iter().filter(|x| !x.is_nan()).collect::<Vec<_>>();
            }
        }
    }

    let n = data.len() as f64;
    if (n as usize) < 1 {
        return Err(KSTestError::SampleTooSmall);
    }

    data.sort_by(|a, b| {
        a.partial_cmp(b)
            .expect("nans should be filtered out by this point so it should always work")
    });

    let theoretical_cdf = data
        .iter()
        .map(|x| distribution.cdf(*x))
        .collect::<Vec<f64>>();

    let d_minus: f64 = zip(&theoretical_cdf, 1..=n as usize)
        .map(|(e, o)| o as f64 / n - e)
        .fold(f64::NEG_INFINITY, |a, b| a.max(b));

    let d_plus: f64 = zip(&theoretical_cdf, 0..n as usize)
        .map(|(e, o)| e - o as f64 / n)
        .fold(f64::NEG_INFINITY, |a, b| a.max(b));

    let (statistic, pvalue) = match method {
        KSOneSampleAlternativeMethod::Less => {
            let statistic = d_plus;
            let pvalue = onesample_birnbaum_tingey_onesided_pvalue(statistic, n);
            (statistic, pvalue)
        }
        KSOneSampleAlternativeMethod::Greater => {
            let statistic = d_minus;
            let pvalue = onesample_birnbaum_tingey_onesided_pvalue(statistic, n);
            (statistic, pvalue)
        }
        KSOneSampleAlternativeMethod::TwoSidedExact => {
            let mut duplicate_check = data.clone(); // should be for small n so not a big deal
            duplicate_check.dedup(); // data should already be sorted above
            if duplicate_check.len() < n as usize {
                return Err(KSTestError::ExactAndTies);
            }
            let statistic = d_plus.max(d_minus);
            if n >= 170.0 {
                return Err(KSTestError::ExactAndTooLarge);
            }
            let pvalue = onesample_durbin_twosided_pvalue(statistic, n as usize);
            (statistic, pvalue)
        }
        KSOneSampleAlternativeMethod::TwoSidedApproximate => {
            let statistic = d_plus.max(d_minus);
            let pvalue = onesample_birnbaum_tingey_onesided_pvalue(statistic, n) * 2.0;
            (statistic, pvalue)
        }
        KSOneSampleAlternativeMethod::TwoSidedAsymptotic => {
            let statistic = d_plus.max(d_minus);
            let pvalue = onesample_kolmogorov_twosided_pvalue(statistic, n);
            (statistic, pvalue)
        }
    };
    let pvalue = clamp(pvalue, 0.0, 1.0);

    Ok((statistic, pvalue))
}

/// The two-sample methods, as `statrs::stats_tests::ks_test::KSTwoSampleAlternativeMethod` (a copy
/// for the same reason).
#[non_exhaustive]
#[rustfmt::skip]
pub enum KSTwoSampleAlternativeMethod {
    /// uses [Hodges (1957)](doi.org/10.1007/BF02589501) (specifically equation 5.3) to calculate
    /// the p-value for the two-sample, one-sided test.
    LessAsymptotic,
    /// see `LessAsymptotic` for more information
    /// uses [Hodges (1957)](doi.org/10.1007/BF02589501) (specifically equation 5.3) to calculate
    /// the p-value for the two-sample, one-sided test.
    GreaterAsymptotic,
    /// uses [Schröer and Trenkler (1995)](https://doi.org/10.1016/0167-9473(94)00040-P) to
    /// calculate the exact p-value for the two-sample, two-sided test. This paper builds on top of
    /// Hodges (1957) accounting for ties. There are some special edge cases (like the sample sizes
    /// being the same length) where more straightforward and/or efficient solutions could be used,
    /// but those are currently considered too niche to be implemented here.
    TwoSidedExact,
    /// calculates an approximated p-value based on asymptotic approximation described in
    /// Kolmogorov (1933). This approximation takes in a single sample size parameter `n` instead
    /// of the two-sample approaches (which take in `m` and `n`). What is supplied is `m` * `n` /
    /// (`m` + `n`).
    TwoSidedAsymptotic,
}

/// Hodges's approximation (1957, equation 5.3), unchanged.
#[rustfmt::skip]
fn twosample_hodge_equation_53_onesided_pvalue(d: f64, m: f64, n: f64) -> f64 {
    let z = d * ((m * n) / (m + n)).sqrt();
    (-2.0 * z.powi(2) - 2.0 * z / 3.0 * (m + 2.0 * n) / ((m * n) * (m + n)).sqrt()).exp()
}

/// The share of the orders of `m` and `n` values whose distance reaches `distance / (m n)`.
#[rustfmt::skip]
fn twosample_schroer_and_trenkler_twosided_pvalue(distance: usize, m: usize, n: usize) -> f64 {
    // The paths to (x, y) for the current x: all of them, and those that count.
    let mut paths = vec![1.0; n + 1];
    let mut reaching = vec![0.0; n + 1];
    for x in 0..=m {
        for y in 0..=n {
            if x > 0 && y > 0 {
                paths[y] += paths[y - 1];
            }
            if (n * x).abs_diff(m * y) >= distance {
                reaching[y] = paths[y];
            } else if y > 0 {
                reaching[y] += reaching[y - 1];
            }
        }
    }
    reaching[n] / paths[n]
}

/// The Kolmogorov-Smirnov test of two samples: the statistic and the p-value.
#[rustfmt::skip]
pub fn ks_twosample(
    mut data1: Vec<f64>,
    mut data2: Vec<f64>,
    method: KSTwoSampleAlternativeMethod,
    nan_policy: NaNPolicy,
) -> Result<(f64, f64), KSTestError> {
    let has_nans1 = data1.iter().any(|x| x.is_nan());
    if has_nans1 {
        match nan_policy {
            NaNPolicy::Propogate => {
                return Ok((f64::NAN, f64::NAN));
            }
            NaNPolicy::Error => {
                return Err(KSTestError::SampleContainsNaN);
            }
            NaNPolicy::Emit => {
                data1 = data1
                    .into_iter()
                    .filter(|x| !x.is_nan())
                    .collect::<Vec<_>>();
            }
        }
    }
    let has_nans2 = data2.iter().any(|x| x.is_nan());
    if has_nans2 {
        match nan_policy {
            NaNPolicy::Propogate => {
                return Ok((f64::NAN, f64::NAN));
            }
            NaNPolicy::Error => {
                return Err(KSTestError::SampleContainsNaN);
            }
            NaNPolicy::Emit => {
                data2 = data2
                    .into_iter()
                    .filter(|x| !x.is_nan())
                    .collect::<Vec<_>>();
            }
        }
    }
    let n1 = data1.len() as f64;
    let n2 = data2.len() as f64;
    if (n1 as usize) < 1 || (n2 as usize) < 1 {
        return Err(KSTestError::SampleTooSmall);
    }
    let n = (n1 as usize).min(n2 as usize);
    let m = (n1 as usize).max(n2 as usize);

    // calculate the test statistic
    data1.sort_by(|a, b| {
        a.partial_cmp(b)
            .expect("nans should be filtered out by this point so it should always work")
    });
    data2.sort_by(|a, b| {
        a.partial_cmp(b)
            .expect("nans should be filtered out by this point so it should always work")
    });
    let mut data_all = [data1.clone(), data2.clone()].concat();
    data_all.sort_by(|a, b| {
        a.partial_cmp(b)
            .expect("nans should be filtered out by this point so it should always work")
    });
    data_all.dedup();

    // The distances are multiples of 1 / (n1 n2), so they are compared as whole
    // numbers. Sums of 1 / n1 and 1 / n2 are not 0 where the two functions meet.
    let (len1, len2) = (data1.len(), data2.len());
    let mut i = 0;
    let mut j = 0;
    let mut above = 0;
    let mut below = 0;

    for x in data_all.iter() {
        while i < len1 && &data1[i] == x {
            i += 1;
        }
        while j < len2 && &data2[j] == x {
            j += 1;
        }
        above = above.max((i * len2).saturating_sub(j * len1));
        below = below.max((j * len1).saturating_sub(i * len2));
    }
    let d_plus = above as f64 / (n1 * n2);
    let d_minus = below as f64 / (n1 * n2);

    let (statistic, pvalue) = match method {
        KSTwoSampleAlternativeMethod::LessAsymptotic => {
            let statistic = d_minus;
            let pvalue = twosample_hodge_equation_53_onesided_pvalue(statistic, m as f64, n as f64);
            (statistic, pvalue)
        }
        KSTwoSampleAlternativeMethod::GreaterAsymptotic => {
            let statistic = d_plus;
            let pvalue = twosample_hodge_equation_53_onesided_pvalue(statistic, m as f64, n as f64);
            (statistic, pvalue)
        }
        KSTwoSampleAlternativeMethod::TwoSidedExact => {
            if (m * n) > 10000 {
                return Err(KSTestError::ExactAndTooLarge);
            }
            let statistic = d_plus.max(d_minus);
            let pvalue = twosample_schroer_and_trenkler_twosided_pvalue(above.max(below), m, n);
            (statistic, pvalue)
        }
        KSTwoSampleAlternativeMethod::TwoSidedAsymptotic => {
            let statistic = d_plus.max(d_minus);
            let en = m as f64 * n as f64 / (m as f64 + n as f64);
            let pvalue = onesample_kolmogorov_twosided_pvalue(statistic, en);
            (statistic, pvalue)
        }
    };

    Ok((statistic, pvalue))
}
