//! `scirs2_stats::wilcoxon_signed_rank`, `mann_whitney_u`, `kruskal_wallis_h`, `friedman_test` and
//! `nonparametric::ks_2samp` with the fix.

use crate::centered::to_f64;
use crate::error::{StatsError, StatsResult};
use scirs2_core::ndarray::{ArrayView1, ArrayView2};
use scirs2_core::numeric::gammainc::chi2_sf;
use scirs2_core::numeric::{Float, NumCast};
use scirs2_stats::nonparametric::NonparametricTestResult;
use std::cmp::Ordering;

/// Rank values with average-rank tie handling.
/// Returns (ranks, tie_group_sizes); a value of its own is a group of size 1.
#[rustfmt::skip]
fn rank_data<F: Float + NumCast>(data: &[F]) -> (Vec<f64>, Vec<usize>) {
    // A value that is no number has no rank, and the others none beside it.
    if data.iter().any(|v| v.is_nan()) {
        return (vec![f64::NAN; data.len()], Vec::new());
    }
    let mut indexed: Vec<(usize, F)> = data.iter().copied().enumerate().collect();
    indexed.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(Ordering::Equal));

    let mut ranks = vec![0.0_f64; data.len()];
    let mut tie_sizes = Vec::new();
    let mut before = 0;
    for group in indexed.chunk_by(|a, b| a.1 == b.1) {
        let size = group.len();
        // The average of the ranks before + 1 to before + size
        let average = before as f64 + (size + 1) as f64 / 2.0;
        for &(index, _) in group {
            ranks[index] = average;
        }
        tie_sizes.push(size);
        before += size;
    }
    (ranks, tie_sizes)
}

/// The statistic H of Kruskal and Wallis, corrected for ties; undefined (NaN) if all values are equal.
#[rustfmt::skip]
pub(crate) fn kruskal_wallis_statistic(samples: &[Vec<f64>]) -> f64 {
    let (ranks, tie_sizes) = rank_data(&samples.concat());
    let n = ranks.len() as f64;
    let mut rest = ranks.as_slice();
    let mut between = 0.0;
    for sample in samples {
        let (group, others) = rest.split_at(sample.len());
        rest = others;
        // Relative to the mean of all ranks, so that nothing cancels.
        let size = sample.len() as f64;
        let distance = group.iter().sum::<f64>() - size * (n + 1.0) / 2.0;
        between += distance * distance / size;
    }
    // Without ties the ranks have the sum of squares n (n^2 - 1) / 12.
    let total = (n * (n * n - 1.0) - tie_term(&tie_sizes)) / 12.0;
    between * (n - 1.0) / total
}

/// Friedman's statistic, corrected for ties within the rows; undefined (NaN) if every row consists of equal
/// values.
#[rustfmt::skip]
pub(crate) fn friedman_statistic<F: Float + NumCast>(data: &ArrayView2<F>) -> f64 {
    let (n, k) = (data.nrows() as f64, data.ncols() as f64);
    let mut rank_sums = vec![0.0; data.ncols()];
    let mut ties = 0.0;
    for row in data.rows() {
        let (ranks, tie_sizes) = rank_data(&row.to_vec());
        for (sum, rank) in rank_sums.iter_mut().zip(ranks) {
            *sum += rank;
        }
        ties += tie_term(&tie_sizes);
    }
    let between: f64 = rank_sums
        .iter()
        .map(|sum| (sum - n * (k + 1.0) / 2.0).powi(2))
        .sum();
    // Without ties the ranks of a row have the sum of squares k (k^2 - 1) / 12.
    let total = (n * k * (k * k - 1.0) - ties) / 12.0;
    between * (k - 1.0) / total
}

/// `sum (t^3 - t)` over the sizes `t` of the groups of equal values.
#[rustfmt::skip]
fn tie_term(tie_sizes: &[usize]) -> f64 {
    tie_sizes
        .iter()
        .map(|&t| {
            let t = t as f64;
            t * (t * t - 1.0)
        })
        .sum()
}

/// The p-value of a rank sum by its normal approximation, for `distance`, the sum minus its
/// expected value, and its standard deviation: the upper tail for "greater", the lower one for "less"
/// and both for any other alternative.
///
/// The continuity correction moves the sum by 1/2, half a step between its values, against the
/// alternative, which makes the p-value larger. If all values are equal the standard deviation is 0 and
/// the p-value 1 with the correction and undefined (NaN) without it.
#[rustfmt::skip]
fn rank_sum_pvalue(distance: f64, sd: f64, alternative: &str, correction: bool) -> f64 {
    let half = if correction { 0.5 } else { 0.0 };
    let tail = |d: f64| scirs2_core::numeric::erf::norm_sf((d - half) / sd);
    match alternative {
        "less" => tail(-distance),
        "greater" => tail(distance),
        _ => {
            // Above 1 where the correction moves the sum past its centre; NaN stays NaN.
            (2.0 * tail(distance.abs())).clamp(0.0, 1.0)
        }
    }
}

/// The rank sums of Wilcoxon's signed-rank test.
#[rustfmt::skip]
pub(crate) struct SignedRanks {
    /// The sum of the ranks of the positive differences
    pub(crate) plus: f64,
    /// The sum of the ranks of the negative differences
    pub(crate) minus: f64,
    /// The expected value of either sum
    mean: f64,
    /// The standard deviation of either sum
    sd: f64,
}

#[rustfmt::skip]
impl SignedRanks {
    /// Ranks the differences by size. With `rank_zeros` the differences of 0 get ranks too, which
    /// are then left out (Pratt, J. Amer. Statist. Assoc. 54 (1959) 655-667); without it they are left
    /// out first (Wilcoxon, Biometrics Bull. 1 (1945) 80-83).
    ///
    /// The sums have the mean `(n (n + 1) - z (z + 1)) / 4` and the variance
    /// `(n (n + 1) (2n + 1) - z (z + 1) (2z + 1) - sum (t^3 - t) / 2) / 24` for `n` ranks, `z` of
    /// them of zeros, and groups of `t` equal sizes (Cureton, J. Amer. Statist. Assoc. 62 (1967)
    /// 1068-1069; Lehmann, Nonparametrics, 1975, section 3.2).
    pub(crate) fn new(differences: &[f64], rank_zeros: bool) -> StatsResult<Self> {
        let used: Vec<f64> = differences
            .iter()
            .copied()
            .filter(|&d| rank_zeros || d != 0.0)
            .collect();
        let zeros = used.iter().filter(|&&d| d == 0.0).count();
        if zeros == used.len() {
            return Err(StatsError::InvalidArgument(
                "All differences are zero, cannot perform Wilcoxon test".to_string(),
            ));
        }

        let sizes: Vec<f64> = used.iter().map(|d| d.abs()).collect();
        let (ranks, tie_sizes) = rank_data(&sizes);
        // No difference has a rank beside one that is no number, and neither sum a value.
        let start = if used.iter().any(|d| d.is_nan()) {
            f64::NAN
        } else {
            0.0
        };
        let (mut plus, mut minus) = (start, start);
        for (&d, &rank) in used.iter().zip(&ranks) {
            if d > 0.0 {
                plus += rank;
            } else if d < 0.0 {
                minus += rank;
            }
        }

        let (n, z) = (used.len() as f64, zeros as f64);
        // The zeros are a group of equal sizes, but not one of the ranks that count.
        let ties = tie_term(&tie_sizes) - tie_term(&[zeros]);
        let squares = |m: f64| m * (m + 1.0) * (2.0 * m + 1.0);
        let variance = (2.0 * (squares(n) - squares(z)) - ties) / 48.0;
        Ok(SignedRanks {
            plus,
            minus,
            mean: (n * (n + 1.0) - z * (z + 1.0)) / 4.0,
            sd: variance.sqrt(),
        })
    }

    /// The p-value; "greater" asks whether the differences tend to be positive.
    pub(crate) fn pvalue(&self, alternative: &str, correction: bool) -> f64 {
        rank_sum_pvalue(self.plus - self.mean, self.sd, alternative, correction)
    }
}

/// The two U statistics of the Mann-Whitney test, and their standard deviation.
#[rustfmt::skip]
pub(crate) struct RankSums {
    /// The number of pairs in which the value of the first sample is the larger one, with 1/2 for
    /// equal ones
    pub(crate) u1: f64,
    /// The same for the second sample
    pub(crate) u2: f64,
    sd: f64,
}

#[rustfmt::skip]
impl RankSums {
    pub(crate) fn new(x: &[f64], y: &[f64]) -> Self {
        let (n1, n2) = (x.len() as f64, y.len() as f64);
        let (ranks, tie_sizes) = rank_data(&[x, y].concat());
        let u1 = ranks[..x.len()].iter().sum::<f64>() - n1 * (n1 + 1.0) / 2.0;
        let n = n1 + n2;
        // Lehmann, Nonparametrics, 1975, eq. 1.45; 0 if all values are equal.
        let cubes = n * (n * n - 1.0);
        let variance = n1 * n2 * (cubes - tie_term(&tie_sizes)) / (12.0 * n * (n - 1.0));
        RankSums {
            u1,
            u2: n1 * n2 - u1,
            sd: variance.sqrt(),
        }
    }

    /// The p-value; "greater" asks whether the first sample tends to have the larger values.
    pub(crate) fn pvalue(&self, alternative: &str, correction: bool) -> f64 {
        // u1 minus its expected value (u1 + u2) / 2
        let distance = (self.u1 - self.u2) / 2.0;
        rank_sum_pvalue(distance, self.sd, alternative, correction)
    }
}

/// Performs the Wilcoxon signed-rank test for paired samples.
///
/// Tests whether two related paired samples come from the same distribution.
/// This is a non-parametric alternative to the paired t-test.
///
/// # Arguments
///
/// * `x` - First sample
/// * `y` - Second sample (paired with x)
/// * `alternative` - "two-sided", "less", or "greater"
/// * `correction` - Whether to apply continuity correction
///
/// # Returns
///
/// A `NonparametricTestResult` with the W statistic (min of W+, W-) and p-value.
#[rustfmt::skip]
pub fn wilcoxon_signed_rank<F>(
    x: &ArrayView1<F>,
    y: &ArrayView1<F>,
    alternative: &str,
    correction: bool,
) -> StatsResult<NonparametricTestResult<F>>
where
    F: Float + std::iter::Sum<F> + NumCast + std::fmt::Display,
{
    if x.is_empty() || y.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input arrays cannot be empty".to_string(),
        ));
    }
    if x.len() != y.len() {
        return Err(StatsError::DimensionMismatch(
            "Input arrays must have equal length for paired test".to_string(),
        ));
    }
    if !["two-sided", "less", "greater"].contains(&alternative) {
        return Err(StatsError::InvalidArgument(format!(
            "alternative must be 'two-sided', 'less', or 'greater', got '{}'",
            alternative
        )));
    }

    let differences: Vec<f64> = x.iter().zip(y).map(|(&a, &b)| to_f64(a - b)).collect();
    let ranks = SignedRanks::new(&differences, false)?;

    Ok(NonparametricTestResult {
        statistic: F::from(ranks.plus.min(ranks.minus)).unwrap_or_else(F::nan),
        pvalue: F::from(ranks.pvalue(alternative, correction)).unwrap_or_else(F::nan),
        test_name: "Wilcoxon signed-rank test".to_string(),
        alternative: alternative.to_string(),
    })
}

/// Performs the Mann-Whitney U test for two independent samples.
///
/// Tests whether observations in one sample tend to be larger than those in the other.
/// This is a non-parametric alternative to the independent two-sample t-test.
///
/// # Arguments
///
/// * `x` - First sample
/// * `y` - Second sample
/// * `alternative` - "two-sided", "less", or "greater"
/// * `use_continuity` - Whether to apply continuity correction
///
/// # Returns
///
/// A `NonparametricTestResult` with the U statistic and p-value.
#[rustfmt::skip]
pub fn mann_whitney_u<F>(
    x: &ArrayView1<F>,
    y: &ArrayView1<F>,
    alternative: &str,
    use_continuity: bool,
) -> StatsResult<NonparametricTestResult<F>>
where
    F: Float + std::iter::Sum<F> + NumCast + std::fmt::Display,
{
    if x.is_empty() || y.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input arrays cannot be empty".to_string(),
        ));
    }
    if !["two-sided", "less", "greater"].contains(&alternative) {
        return Err(StatsError::InvalidArgument(format!(
            "alternative must be 'two-sided', 'less', or 'greater', got '{}'",
            alternative
        )));
    }

    let [x, y] = [x, y].map(|sample| sample.iter().map(|&v| to_f64(v)).collect::<Vec<_>>());
    let ranks = RankSums::new(&x, &y);
    let statistic = match alternative {
        "two-sided" => ranks.u1.min(ranks.u2),
        _ => ranks.u1,
    };

    Ok(NonparametricTestResult {
        statistic: F::from(statistic).unwrap_or_else(F::nan),
        pvalue: F::from(ranks.pvalue(alternative, use_continuity)).unwrap_or_else(F::nan),
        test_name: "Mann-Whitney U test".to_string(),
        alternative: alternative.to_string(),
    })
}

/// Performs the Kruskal-Wallis H test for k independent samples.
///
/// Tests whether the population medians of all groups are equal. This is a
/// non-parametric alternative to one-way ANOVA.
///
/// # Arguments
///
/// * `samples` - Slice of array views, one per group
///
/// # Returns
///
/// A `NonparametricTestResult` with the H statistic and p-value (chi-square approx).
#[rustfmt::skip]
pub fn kruskal_wallis_h<F>(samples: &[ArrayView1<F>]) -> StatsResult<NonparametricTestResult<F>>
where
    F: Float + std::iter::Sum<F> + NumCast + std::fmt::Display,
{
    if samples.len() < 2 {
        return Err(StatsError::InvalidArgument(
            "At least 2 groups required for Kruskal-Wallis test".to_string(),
        ));
    }
    for (i, s) in samples.iter().enumerate() {
        if s.is_empty() {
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
    let p = chi2_sf(h, (samples.len() - 1) as f64);

    Ok(NonparametricTestResult {
        statistic: F::from(h).unwrap_or_else(F::nan),
        pvalue: F::from(p).unwrap_or_else(F::nan),
        test_name: "Kruskal-Wallis H test".to_string(),
        alternative: "not all medians are equal".to_string(),
    })
}

/// Performs the Friedman test for related samples (repeated measures).
///
/// Tests whether the distributions of k related groups are identical.
/// This is a non-parametric alternative to repeated measures ANOVA.
///
/// # Arguments
///
/// * `data` - A 2D array where rows are subjects and columns are treatments/conditions
///
/// # Returns
///
/// A `NonparametricTestResult` with the chi-square statistic and p-value.
#[rustfmt::skip]
pub fn friedman_test<F>(data: &ArrayView2<F>) -> StatsResult<NonparametricTestResult<F>>
where
    F: Float + std::iter::Sum<F> + NumCast + std::fmt::Display,
{
    let n = data.nrows();
    let k = data.ncols();

    if n < 2 || k < 2 {
        return Err(StatsError::InvalidArgument(
            "At least 2 subjects and 2 treatments required for Friedman test".to_string(),
        ));
    }

    let chi2 = friedman_statistic(data);
    let p = chi2_sf(chi2, (k - 1) as f64);

    Ok(NonparametricTestResult {
        statistic: F::from(chi2).unwrap_or_else(F::nan),
        pvalue: F::from(p).unwrap_or_else(F::nan),
        test_name: "Friedman test".to_string(),
        alternative: "not all treatment effects are equal".to_string(),
    })
}

/// Performs the two-sample Kolmogorov-Smirnov test.
///
/// Tests whether two samples come from the same distribution.
///
/// # Arguments
///
/// * `x` - First sample
/// * `y` - Second sample
/// * `alternative` - "two-sided", "less", or "greater"
///
/// # Returns
///
/// A `NonparametricTestResult` with the KS statistic (D) and p-value.
#[rustfmt::skip]
pub fn ks_2samp<F>(
    x: &ArrayView1<F>,
    y: &ArrayView1<F>,
    alternative: &str,
) -> StatsResult<NonparametricTestResult<F>>
where
    F: Float + std::iter::Sum<F> + NumCast + std::fmt::Display,
{
    if x.is_empty() || y.is_empty() {
        return Err(StatsError::InvalidArgument(
            "Input arrays cannot be empty".to_string(),
        ));
    }
    if !["two-sided", "less", "greater"].contains(&alternative) {
        return Err(StatsError::InvalidArgument(format!(
            "alternative must be 'two-sided', 'less', or 'greater', got '{}'",
            alternative
        )));
    }

    let [xs, ys] = [x, y].map(|v| v.iter().map(|&v| to_f64(v)).collect::<Vec<f64>>());
    let (above, below) = ks_distances(&xs, &ys);
    let d = match alternative {
        "less" => above,
        "greater" => below,
        _ => above.max(below),
    };
    let p = ks_two_sample_p_value(d, xs.len(), ys.len(), alternative);

    Ok(NonparametricTestResult {
        statistic: F::from(d).unwrap_or_else(F::nan),
        pvalue: F::from(p).unwrap_or_else(F::nan),
        test_name: "Kolmogorov-Smirnov two-sample test".to_string(),
        alternative: alternative.to_string(),
    })
}

/// The largest values of `F1 - F2` and of `F2 - F1` for the empirical distribution functions of two
/// samples; NaN if a value is NaN. They are compared only after all equal values have been passed.
#[rustfmt::skip]
pub(crate) fn ks_distances(x: &[f64], y: &[f64]) -> (f64, f64) {
    if x.iter().chain(y).any(|v| v.is_nan()) {
        return (f64::NAN, f64::NAN);
    }
    let sorted = |sample: &[f64]| {
        let mut sample = sample.to_vec();
        sample.sort_by(f64::total_cmp);
        sample
    };
    let (x, y) = (sorted(x), sorted(y));
    let (mut i, mut j) = (0, 0);
    let (mut above, mut below) = (0.0_f64, 0.0_f64);
    while i < x.len() && j < y.len() {
        let value = x[i].min(y[j]);
        i += x[i..].iter().take_while(|&&v| v == value).count();
        j += y[j..].iter().take_while(|&&v| v == value).count();
        let difference = i as f64 / x.len() as f64 - j as f64 / y.len() as f64;
        above = above.max(difference);
        below = below.max(-difference);
    }
    (above, below)
}

/// The p-value of the two-sample Kolmogorov-Smirnov test with the distance `d`, for large samples.
///
/// With `z = d sqrt(n1 n2 / (n1 + n2))` the two-sided test has Kolmogorov's limit distribution
/// (N. Smirnov, "Table for estimating the goodness of fit of empirical distributions", Annals of
/// Mathematical Statistics 19 (1948)), and a one-sided test `exp(-2 z^2)` with the correction of
/// J. L. Hodges, "The significance probability of the Smirnov two-sample test", Arkiv foer Matematik 3
/// (1958), equation 5.3.
#[rustfmt::skip]
pub(crate) fn ks_two_sample_p_value(d: f64, n1: usize, n2: usize, alternative: &str) -> f64 {
    let (n, m) = (n1.min(n2) as f64, n1.max(n2) as f64);
    let z = d * (m * n / (m + n)).sqrt();
    if alternative == "two-sided" {
        kolmogorov_upper_tail(z)
    } else {
        (-2.0 * z * z - 2.0 * z * (m + 2.0 * n) / (3.0 * (m * n * (m + n)).sqrt())).exp()
    }
}

/// `P(K > z)` for Kolmogorov's distribution: `2 sum (-1)^(k-1) exp(-2 k^2 z^2)` for large `z`, and for
/// small `z` one minus the same function after Jacobi's transformation of the theta series (DLMF 20.7.32).
#[rustfmt::skip]
fn kolmogorov_upper_tail(z: f64) -> f64 {
    use std::f64::consts::PI;
    if z <= 0.0 {
        1.0
    } else if z < 1.0 {
        let term = |k: f64| (-(k * PI / z).powi(2) / 8.0).exp();
        1.0 - (2.0 * PI).sqrt() / z * (term(1.0) + term(3.0) + term(5.0))
    } else {
        let term = |k: f64| (-2.0 * (k * z).powi(2)).exp();
        2.0 * (term(1.0) - term(2.0) + term(3.0) - term(4.0))
    }
}
