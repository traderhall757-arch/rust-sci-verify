//! `scirs2_stats::wilcoxon`, `mann_whitney`, `kruskal_wallis` and `friedman` with the fix.

use crate::centered::to_f64;
use crate::error::{StatsError, StatsResult};
use crate::nonparametric::{RankSums, SignedRanks, friedman_statistic, kruskal_wallis_statistic};
use scirs2_core::ndarray::ArrayView1;
use scirs2_core::numeric::gammainc::chi2_sf;
use scirs2_core::numeric::{Float, NumCast};

/// Performs the Wilcoxon signed-rank test for paired samples.
///
/// The Wilcoxon signed-rank test is a non-parametric statistical test that compares
/// two related samples to assess whether their population mean ranks differ. It's an
/// alternative to the paired t-test when the data cannot be assumed to be normally
/// distributed.
///
/// # Arguments
///
/// * `x` - First array of observations
/// * `y` - Second array of observations (paired with `x`)
/// * `zero_method` - How to handle zero differences: "wilcox" (default), "pratt", or "zsplit"
/// * `correction` - Whether to apply continuity correction
///
/// # Returns
///
/// A tuple containing (test statistic, p-value)
#[rustfmt::skip]
pub fn wilcoxon<F>(
    x: &ArrayView1<F>,
    y: &ArrayView1<F>,
    zero_method: &str,
    correction: bool,
) -> StatsResult<(F, F)>
where
    F: Float + std::iter::Sum<F> + std::ops::Div<Output = F> + NumCast + std::fmt::Display,
{
    // Check if the arrays are empty
    if x.is_empty() || y.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input arrays cannot be empty".to_string(),
        ));
    }

    // Check if the arrays have the same length
    if x.len() != y.len() {
        return Err(StatsError::DimensionMismatch(
            "Input arrays must have the same length for paired test".to_string(),
        ));
    }

    let rank_zeros = match zero_method {
        // Remove zero differences
        "wilcox" => false,
        // Include zeros in ranking
        "pratt" => true,
        "zsplit" => {
            // Split zeros evenly between positive and negative ranks
            // This is more complex and would require special handling
            return Err(StatsError::InvalidArgument(
                "zsplit _method not implemented yet".to_string(),
            ));
        }
        _ => {
            return Err(StatsError::InvalidArgument(format!(
                "Unknown zero_method: {}. Use 'wilcox', 'pratt', or 'zsplit'",
                zero_method
            )))
        }
    };

    let differences: Vec<f64> = x.iter().zip(y).map(|(&a, &b)| to_f64(a - b)).collect();
    let ranks = SignedRanks::new(&differences, rank_zeros)?;

    // The test statistic is the smaller of W+ and W-
    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    Ok((
        convert(ranks.plus.min(ranks.minus)),
        convert(ranks.pvalue("two-sided", correction)),
    ))
}

/// Performs the Mann-Whitney U test for independent samples.
///
/// The Mann-Whitney U test (also known as Wilcoxon rank-sum test) is a non-parametric
/// test for assessing whether two independent samples come from the same distribution.
/// It's an alternative to the independent t-test when the data cannot be assumed to be
/// normally distributed.
///
/// # Arguments
///
/// * `x` - First array of observations
/// * `y` - Second array of observations
/// * `alternative` - Alternative hypothesis: "two-sided" (default), "less", or "greater"
/// * `use_continuity` - Whether to apply continuity correction
///
/// # Returns
///
/// A tuple containing (test statistic, p-value)
#[rustfmt::skip]
pub fn mann_whitney<F>(
    x: &ArrayView1<F>,
    y: &ArrayView1<F>,
    alternative: &str,
    use_continuity: bool,
) -> StatsResult<(F, F)>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + NumCast
        + std::fmt::Debug
        + std::fmt::Display,
{
    // Check if the arrays are empty
    if x.is_empty() || y.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input arrays cannot be empty".to_string(),
        ));
    }

    // Check alternative parameter
    match alternative {
        "two-sided" | "less" | "greater" => {}
        _ => {
            return Err(StatsError::InvalidArgument(format!(
                "Unknown alternative: {}. Use 'two-sided', 'less', or 'greater'",
                alternative
            )))
        }
    }

    let [x, y] = [x, y].map(|sample| sample.iter().map(|&v| to_f64(v)).collect::<Vec<_>>());
    let ranks = RankSums::new(&x, &y);

    // The Mann-Whitney U statistic is the minimum of U1 and U2
    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    Ok((
        convert(ranks.u1.min(ranks.u2)),
        convert(ranks.pvalue(alternative, use_continuity)),
    ))
}

/// Performs the Kruskal-Wallis H-test for independent samples.
///
/// The Kruskal-Wallis H-test is a non-parametric method for testing whether
/// samples originate from the same distribution. It is used for comparing
/// two or more independent samples of equal or different sizes.
///
/// # Arguments
///
/// * `samples` - A vector of arrays, where each array contains the observations for one group
///
/// # Returns
///
/// A tuple containing (H statistic, p-value)
#[rustfmt::skip]
pub fn kruskal_wallis<F>(samples: &[ArrayView1<F>]) -> StatsResult<(F, F)>
where
    F: Float + std::iter::Sum<F> + std::ops::Div<Output = F> + NumCast + std::fmt::Display,
{
    // Check if there are at least two groups
    if samples.len() < 2 {
        return Err(StatsError::InvalidArgument(
            "At least two samples are required for Kruskal-Wallis test".to_string(),
        ));
    }

    // Check if any group is empty
    for (i, sample) in samples.iter().enumerate() {
        if sample.is_empty() {
            return Err(StatsError::InvalidArgument(format!(
                "Sample {} is empty",
                i
            )));
        }
    }

    let samples: Vec<Vec<f64>> = samples
        .iter()
        .map(|sample| sample.iter().map(|&v| to_f64(v)).collect())
        .collect();
    let h = kruskal_wallis_statistic(&samples);

    // Calculate p-value (chi-square distribution with k-1 degrees of freedom)
    let p_value = chi2_sf(h, (samples.len() - 1) as f64);

    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    Ok((convert(h), convert(p_value)))
}

/// Performs the Friedman test for repeated measures.
///
/// The Friedman test is a non-parametric statistical test used to detect differences
/// in treatments across multiple test attempts. It is similar to the Kruskal-Wallis test,
/// but used for dependent samples (repeated measures design).
///
/// # Arguments
///
/// * `data` - A matrix where rows represent subjects and columns represent treatments/conditions
///
/// # Returns
///
/// A tuple containing (chi-square statistic, p-value)
#[rustfmt::skip]
pub fn friedman<F>(data: &scirs2_core::ndarray::ArrayView2<F>) -> StatsResult<(F, F)>
where
    F: Float
        + std::iter::Sum<F>
        + std::ops::Div<Output = F>
        + NumCast
        + std::ops::AddAssign
        + std::fmt::Display,
{
    // Get the number of subjects (n) and treatments (k)
    let n = data.nrows();
    let k = data.ncols();

    // Check if there are at least 2 subjects and 2 treatments
    if n < 2 || k < 2 {
        return Err(StatsError::InvalidArgument(
            "At least 2 subjects and 2 treatments are required for Friedman test".to_string(),
        ));
    }

    let chi2 = friedman_statistic(data);

    // Calculate p-value (chi-square distribution with k-1 degrees of freedom)
    let p_value = chi2_sf(chi2, (k - 1) as f64);

    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    Ok((convert(chi2), convert(p_value)))
}
