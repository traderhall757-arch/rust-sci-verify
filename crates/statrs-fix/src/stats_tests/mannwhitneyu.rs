//! The Mann-Whitney U test with the exact tail fixed and asymptotic
//! p-values from `sf` (finding 050).

use crate::distribution::Normal;
use num_traits::clamp;
use statrs::distribution::ContinuousCDF;
use statrs::stats_tests::Alternative;
use statrs::stats_tests::mannwhitneyu::{MannWhitneyUError, MannWhitneyUMethod};

#[rustfmt::skip]
fn rankdata_mwu<T: PartialOrd>(mut y: Vec<T>) -> Result<(Vec<f64>, Vec<usize>), MannWhitneyUError> {
    let mut j = (0..y.len()).collect::<Vec<usize>>();

    // check to make sure data can be compared to generate the ranks
    for i in 0..y.len() {
        for k in i + 1..y.len() {
            if y[i].partial_cmp(&y[k]).is_none() {
                return Err(MannWhitneyUError::UncomparableData);
            }
        }
    }

    // calculate the ordinal rank minus 1 (ordinal index) in j which is roughly equivalent to
    // np.argsort. Additionally sort xy at the same time
    let mut zipped: Vec<_> = j.into_iter().zip(y).collect();
    zipped.sort_by(|(_, a), (_, b)| {
        a.partial_cmp(b)
            .expect("NaN should not exist or be filtered out by this point")
    });
    (j, y) = zipped.into_iter().unzip();

    let mut ranks_sorted: Vec<f64> = vec![999.0; y.len()];
    let mut t: Vec<usize> = vec![999; y.len()];

    let mut k = 0;
    let mut count = 1;
    let n = y.len();

    for i in 1..n {
        if y[i] != y[i - 1] {
            let ordinal_rank = k + 1;
            let rank = ordinal_rank as f64 + (count as f64 - 1.0) / 2.0;
            // repeat the rank in the event of ties
            ranks_sorted[k..i].fill(rank);
            // for ties, match scipy logic and have first occurrence be the count
            // and all additional occurrences be 0
            t[k] = count;
            t[(k + 1)..i].fill(0);

            // reset to handle next occurrence of a unique value
            k = i;
            count = 0;
        }
        count += 1;
    }

    // handle from the last set of unique values to the end
    // same logic as above except goes until n (instead of i) including the last count increment
    let ordinal_rank = k + 1;
    let rank = ordinal_rank as f64 + (count as f64 - 1.0) / 2.0;
    ranks_sorted[k..n].fill(rank);
    t[k] = count;
    t[(k + 1)..n].fill(0);

    // leverage the ordinal indices from j to reverse into to the original ordering
    let mut ranks = ranks_sorted;
    let mut zipped: Vec<_> = j.into_iter().zip(ranks).collect();
    zipped.sort_by(|(i, _), (j, _)| i.partial_cmp(j).unwrap());
    (_, ranks) = zipped.into_iter().unzip::<usize, f64, Vec<_>, Vec<_>>();

    Ok((ranks, t))
}

#[rustfmt::skip]
fn calc_mwu_asymptotic_pvalue(
    u: f64,
    n1: usize,
    n2: usize,
    t: Vec<usize>,
    continuity: bool,
) -> f64 {
    let mu = ((n1 * n2) as f64) / 2.0;

    let tie_term = t.iter().map(|x| x.pow(3) - x).sum::<usize>();

    let n1 = n1 as f64;
    let n2 = n2 as f64;
    let n = n1 + n2;

    let s: f64 = (n1 * n2 / 12.0 * ((n + 1.0) - tie_term as f64 / (n * (n - 1.0)))).sqrt();

    let mut numerator = u - mu;
    if continuity {
        numerator -= 0.5;
    }

    let z = numerator / s;

    // NOTE: z could be infinity (if all input values are the same for example)
    // but the Normal CDF should handle this in a consistent way with scipy
    // The upper tail from `sf`: `1.0 - cdf` keeps the cdf's rounding error of
    // up to 1.1e-16 and is 0 for p-values below that.
    let norm_dist = Normal::default();
    norm_dist.sf(z)
}

#[rustfmt::skip]
fn calc_mwu_exact_pvalue(u: f64, n1: usize, n2: usize) -> f64 {
    let n = n1 + n2;
    let k = n1.min(n2); // use the smaller of the two for less combinations to go through
    let mut a: Vec<usize> = (0..n).collect();

    // placeholder for number of times U (observed) is smaller than the universe of U values
    let mut numerator = 0;
    let mut total = 0; // total combinations (universe of U values)

    loop {
        // calculate the number of times the hypothesis is rejected
        //
        // add k since index 0 all the indices need to be shifted by 1 to represent ranks
        let r1 = a[0..k].iter().sum::<usize>() + k;
        let u_generic = r1 - (k * (k + 1)) / 2;
        if u <= (u_generic as f64) {
            numerator += 1;
        }
        total += 1;

        // handle generating the next combination of n choose k (non-recursively)
        //
        // figure out the right most index g
        let mut i = k;
        while i > 0 {
            i -= 1;
            if a[i] != i + n - k {
                break;
            }
        }

        // all combinations have been generated since the first index is at its max value
        if i == 0 && a[i] == n - k {
            break;
        }

        a[i] += 1;

        for j in i + 1..k {
            a[j] = a[j - 1] + 1;
        }
    }

    // The null distribution of U is the same whichever sample has the k
    // values, so the count is P(U >= u) in both cases.
    numerator as f64 / total as f64
}

/// The Mann-Whitney U test of samples `x` and `y`: the statistic U of `x`
/// and the p-value.
#[rustfmt::skip]
pub fn mannwhitneyu<T: PartialOrd + Clone>(
    x: &[T],
    y: &[T],
    method: MannWhitneyUMethod,
    alternative: Alternative,
) -> Result<(f64, f64), MannWhitneyUError> {
    let n1 = x.len();
    let n2 = y.len();

    if n1 == 0 || n2 == 0 {
        return Err(MannWhitneyUError::SampleTooSmall);
    }

    let mut x = x.to_vec();
    let mut y = y.to_vec();
    x.append(&mut y);

    let (ranks, t) = rankdata_mwu(x)?;
    // NOTE: in the case of ties (eg: x = &[1, 2, 3] and y = &[3, 4, 5]), the U statistic can be a float
    // (being #.5). When there are no ties, U will always be a whole number
    let r1 = ranks[..n1].iter().sum::<f64>();
    let u1 = r1 - (n1 * (n1 + 1) / 2) as f64;
    let u2 = (n1 * n2) as f64 - u1;

    // f is a factor to apply to the p-value in a two-sided test
    let (u, f) = match alternative {
        Alternative::Greater => (u1, 1),
        Alternative::Less => (u2, 1),
        Alternative::TwoSided => (u1.max(u2), 2),
    };

    let mut pvalue = match method {
        MannWhitneyUMethod::Automatic => {
            if (n1 > 8 && n2 > 8) || t.iter().any(|x| x > &1usize) {
                calc_mwu_asymptotic_pvalue(u, n1, n2, t, true)
            } else {
                calc_mwu_exact_pvalue(u, n1, n2)
            }
        }
        MannWhitneyUMethod::Exact => {
            if t.iter().any(|x| x > &1usize) {
                return Err(MannWhitneyUError::ExactMethodWithTiesInData);
            }
            calc_mwu_exact_pvalue(u, n1, n2)
        }
        MannWhitneyUMethod::AsymptoticInclContinuityCorrection => {
            calc_mwu_asymptotic_pvalue(u, n1, n2, t, true)
        }
        MannWhitneyUMethod::AsymptoticExclContinuityCorrection => {
            calc_mwu_asymptotic_pvalue(u, n1, n2, t, false)
        }
    };

    pvalue *= f as f64;
    pvalue = clamp(pvalue, 0.0, 1.0);

    Ok((u1, pvalue))
}
