//! Fisher's exact test with both tails of the two-sided p-value summed directly, and a window for
//! equally probable tables that only absorbs rounding errors (finding 051).

use crate::distribution::internal::integral_search;
use crate::distribution::{DiscreteCDF as _, Hypergeometric};
use statrs::distribution::{Discrete as _, HypergeometricError};
use statrs::statistics::{Max as _, Min as _};
use statrs::stats_tests::Alternative;
use statrs::stats_tests::fisher::FishersExactTestError;

/// Two tables whose probabilities differ by less than this factor count as equally probable.
#[rustfmt::skip]
const TIE: f64 = 1.0 + 1e-14;

/// The probability of all tables that are at most as probable as the one with `observed`
/// successes drawn: the two ends of the support, the other one found by bisection.
#[rustfmt::skip]
fn two_sided_pvalue(dist: &Hypergeometric, observed: u64) -> f64 {
    let limit = dist.pmf(observed) * TIE;
    let mode = dist.peak();
    if dist.pmf(mode) <= limit {
        return 1.0;
    }
    let (min, max) = (dist.min(), dist.max());
    let above = if observed > mode {
        observed
    } else if dist.pmf(max) <= limit {
        integral_search(|&x| dist.pmf(x) <= limit, mode, max)
    } else {
        max + 1
    };
    // The first count that is too probable, so that the lower end stops before it.
    let below = if observed < mode {
        observed + 1
    } else if dist.pmf(min) <= limit {
        integral_search(|&x| dist.pmf(x) > limit, min, mode)
    } else {
        min
    };
    let lower = if below > min {
        dist.cdf(below - 1)
    } else {
        0.0
    };
    lower + dist.sf(above - 1)
}

/// The odds ratio of the table `[a, b, c, d]` (row by row) and the p-value of [`fishers_exact`].
#[rustfmt::skip]
pub fn fishers_exact_with_odds_ratio(
    table: &[u64; 4],
    alternative: Alternative,
) -> Result<(f64, f64), FishersExactTestError> {
    // If both values in a row or column are zero, p-value is 1 and odds ratio is NaN.
    match table {
        [0, _, 0, _] | [_, 0, _, 0] => return Ok((f64::NAN, 1.0)), // both 0 in a row
        [0, 0, _, _] | [_, _, 0, 0] => return Ok((f64::NAN, 1.0)), // both 0 in a column
        _ => (),                                                   // continue
    }

    let odds_ratio = {
        if table[1] > 0 && table[2] > 0 {
            // The products need not fit in 64 bits.
            let product = |a: u64, b: u64| (u128::from(a) * u128::from(b)) as f64;
            product(table[0], table[3]) / product(table[1], table[2])
        } else {
            f64::INFINITY
        }
    };

    let p_value = fishers_exact(table, alternative)?;
    Ok((odds_ratio, p_value))
}

/// The p-value of Fisher's exact test on the table `[a, b, c, d]` (row by row).
#[rustfmt::skip]
pub fn fishers_exact(
    table: &[u64; 4],
    alternative: Alternative,
) -> Result<f64, FishersExactTestError> {
    // If both values in a row or column are zero, the p-value is 1 and the odds ratio is NaN.
    match table {
        [0, _, 0, _] | [_, 0, _, 0] => return Ok(1.0), // both 0 in a row
        [0, 0, _, _] | [_, _, 0, 0] => return Ok(1.0), // both 0 in a column
        _ => (),                                       // continue
    }

    // The sums below are no larger than that of all four counts. Where it needs more
    // than 64 bits, there is no such population for the successes to be from.
    if table
        .iter()
        .try_fold(0_u64, |sum, &count| sum.checked_add(count))
        .is_none()
    {
        return Err(HypergeometricError::TooManySuccesses.into());
    }

    let n1 = table[0] + table[1];
    let n2 = table[2] + table[3];
    let n = table[0] + table[2];

    let p_value = {
        let population = n1 + n2;
        let successes = n1;

        match alternative {
            Alternative::Less => {
                let draws = n;
                let dist = Hypergeometric::new(population, successes, draws)?;
                dist.cdf(table[0])
            }
            Alternative::Greater => {
                let draws = table[1] + table[3];
                let dist = Hypergeometric::new(population, successes, draws)?;
                dist.cdf(table[1])
            }
            Alternative::TwoSided => {
                let draws = n;
                let dist = Hypergeometric::new(population, successes, draws)?;

                two_sided_pvalue(&dist, table[0])
            }
        }
    };

    Ok(p_value.min(1.0))
}
