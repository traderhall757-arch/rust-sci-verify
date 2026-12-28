//! `scirs2_stats`'s correlations with the fix.

mod pvalue;

use crate::centered::{deviations, line, to_f64};
use crate::error::StatsResult;
use crate::error_standardization::ErrorMessages;
use scirs2_core::ndarray::{ArrayBase, Data, Dimension, Ix1, Ix2};
use scirs2_core::numeric::{Float, NumCast};

/// Compute the Pearson correlation coefficient between two arrays.
///
/// The Pearson correlation coefficient measures the linear correlation between two
/// datasets. It ranges from -1 (perfect negative correlation) to 1 (perfect positive
/// correlation), with 0 indicating no linear correlation.
///
/// # Arguments
///
/// * `x` - First input array
/// * `y` - Second input array
///
/// # Returns
///
/// The Pearson correlation coefficient
#[rustfmt::skip]
pub fn pearson_r<F, D>(x: &ArrayBase<D, Ix1>, y: &ArrayBase<D, Ix1>) -> StatsResult<F>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + scirs2_core::simd_ops::SimdUnifiedOps
        + 'static,
    D: Data<Elem = F>,
    Ix1: Dimension,
{
    // Use standardized validation
    if x.is_empty() {
        return Err(ErrorMessages::empty_array("x"));
    }

    if y.is_empty() {
        return Err(ErrorMessages::empty_array("y"));
    }

    if x.len() != y.len() {
        return Err(ErrorMessages::length_mismatch("x", x.len(), "y", y.len()));
    }

    coefficient(x, y)
}

/// Pearson's coefficient of two samples of the same length, at least 1.
#[rustfmt::skip]
fn pearson_coefficient(x: &[f64], y: &[f64]) -> StatsResult<f64> {
    let n = x.len() as f64;
    let mean = |v: &[f64]| v.iter().sum::<f64>() / n;
    let (mean_x, mean_y) = (mean(x), mean(y));
    let [mut rest_x, mut rest_y, mut sum_x2, mut sum_y2, mut sum_xy] = [0.0_f64; 5];
    for (&a, &b) in x.iter().zip(y) {
        let (dx, dy) = (a - mean_x, b - mean_y);
        rest_x += dx;
        rest_y += dy;
        sum_x2 += dx * dx;
        sum_y2 += dy * dy;
        sum_xy += dx * dy;
    }
    // The rounded means are off by the means of the deviations from them.
    sum_x2 -= rest_x * rest_x / n;
    sum_y2 -= rest_y * rest_y / n;
    sum_xy -= rest_x * rest_y / n;

    // Neither overflow nor underflow, and means that are right to a small part of the spread:
    // these sums are accurate. Anything else, constant samples included, is left to `line`,
    // which is slower but right for all data.
    let accurate = |squares: f64, rest: f64| {
        (1e-140..1e140).contains(&squares) && rest * rest / n < 1e-3 * squares
    };
    if accurate(sum_x2, rest_x) && accurate(sum_y2, rest_y) {
        return Ok((sum_xy / (sum_x2 * sum_y2).sqrt()).clamp(-1.0, 1.0));
    }
    match line(x, y) {
        Some(line) if !(line.r.is_nan() && is_constant(y)) => Ok(line.r),
        _ => Err(zero_variance()),
    }
}

/// Pearson's correlation of two samples of the same length, for the functions that are named after the way they once
/// computed it. An error if it is undefined because a sample is constant.
#[rustfmt::skip]
pub(crate) fn coefficient<F, D1, D2>(
    x: &ArrayBase<D1, Ix1>,
    y: &ArrayBase<D2, Ix1>,
) -> StatsResult<F>
where
    F: Float,
    D1: Data<Elem = F>,
    D2: Data<Elem = F>,
{
    let x: Vec<f64> = x.iter().map(|&v| to_f64(v)).collect();
    let y: Vec<f64> = y.iter().map(|&v| to_f64(v)).collect();
    let corr = pearson_coefficient(&x, &y)?;
    Ok(F::from(corr).unwrap_or_else(F::nan))
}

/// Spearman's correlation, likewise.
#[rustfmt::skip]
pub(crate) fn rank_coefficient<F, D>(x: &ArrayBase<D, Ix1>, y: &ArrayBase<D, Ix1>) -> StatsResult<F>
where
    F: Float,
    D: Data<Elem = F>,
{
    let [x_ranks, y_ranks] = ranks_of_both(x, y)?;
    let corr = pearson_coefficient(&x_ranks, &y_ranks)?;
    Ok(F::from(corr).unwrap_or_else(F::nan))
}

/// The partial correlation of `x` and `y` given the columns of `z`, likewise.
#[rustfmt::skip]
pub(crate) fn partial_coefficient<F, D1, D2>(
    x: &ArrayBase<D1, Ix1>,
    y: &ArrayBase<D1, Ix1>,
    z: &ArrayBase<D2, Ix2>,
) -> StatsResult<F>
where
    F: Float,
    D1: Data<Elem = F>,
    D2: Data<Elem = F>,
{
    let (x_resid, y_resid) = partial_residuals(x, y, z)?;
    let corr = pearson_coefficient(&x_resid, &y_resid)?;
    Ok(F::from(corr).unwrap_or_else(F::nan))
}

#[rustfmt::skip]
fn is_constant(v: &[f64]) -> bool {
    v.iter().all(|a| *a == v[0])
}

#[rustfmt::skip]
fn zero_variance() -> crate::error::StatsError {
    ErrorMessages::numerical_instability(
        "correlation calculation",
        "Cannot compute correlation when one or both variables have zero variance. Check that your data has sufficient variation.",
    )
}

/// Pearson's coefficient of two samples of the same length and its p-value with `df`
/// degrees of freedom.
#[rustfmt::skip]
fn correlation_test(x: &[f64], y: &[f64], df: usize, alternative: &str) -> StatsResult<(f64, f64)> {
    match line(x, y) {
        Some(line) if !(line.r.is_nan() && is_constant(y)) => {
            Ok((line.r, pvalue::p_value(line.ratio, df as f64, alternative)))
        }
        _ => Err(zero_variance()),
    }
}

#[rustfmt::skip]
fn check_alternative(alternative: &str) -> StatsResult<()> {
    match alternative {
        "two-sided" | "less" | "greater" => Ok(()),
        _ => Err(crate::error::StatsError::InvalidArgument(format!(
            "Invalid alternative parameter: '{}'. Use 'two-sided', 'less', or 'greater'.",
            alternative
        ))),
    }
}

/// A pair of `f64` results in the caller's type.
#[rustfmt::skip]
fn results<F: Float + NumCast>((coefficient, p_value): (f64, f64)) -> (F, F) {
    let convert = |v: f64| F::from(v).unwrap_or_else(F::nan);
    (convert(coefficient), convert(p_value))
}

/// Compute the Spearman rank correlation coefficient between two arrays.
///
/// The Spearman correlation coefficient is the Pearson correlation coefficient
/// computed on the ranks of the data. It assesses how well the relationship
/// between two variables can be described using a monotonic function,
/// making it robust to outliers and non-linear relationships.
///
/// # Arguments
///
/// * `x` - First input array
/// * `y` - Second input array
///
/// # Returns
///
/// The Spearman rank correlation coefficient
#[rustfmt::skip]
pub fn spearman_r<F, D>(x: &ArrayBase<D, Ix1>, y: &ArrayBase<D, Ix1>) -> StatsResult<F>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + scirs2_core::simd_ops::SimdUnifiedOps
        + 'static,
    D: Data<Elem = F>,
    Ix1: Dimension,
{
    rank_coefficient(x, y)
}

/// The ranks of the values in each sample, equal values sharing their average rank. A value that is no number has no
/// rank, and the others none beside it: they are all NaN.
#[rustfmt::skip]
fn ranks_of_both<F, D>(x: &ArrayBase<D, Ix1>, y: &ArrayBase<D, Ix1>) -> StatsResult<[Vec<f64>; 2]>
where
    F: Float,
    D: Data<Elem = F>,
{
    // Use standardized validation
    if x.is_empty() {
        return Err(ErrorMessages::empty_array("x"));
    }

    if y.is_empty() {
        return Err(ErrorMessages::empty_array("y"));
    }

    if x.len() != y.len() {
        return Err(ErrorMessages::length_mismatch("x", x.len(), "y", y.len()));
    }

    Ok([doubled_ranks(x), doubled_ranks(y)])
}

/// Twice the average rank of every value less 1: a correlation does not depend on the unit and the origin of the ranks.
#[rustfmt::skip]
fn doubled_ranks<F, D>(v: &ArrayBase<D, Ix1>) -> Vec<f64>
where
    F: Float,
    D: Data<Elem = F>,
{
    let mut ranks = vec![f64::NAN; v.len()];
    // Not sorted: that panics for more than 20 values.
    if v.iter().any(|a| a.is_nan()) {
        return ranks;
    }
    let mut sorted: Vec<(F, usize)> = v.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    sorted.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let mut before = 0;
    for group in sorted.chunk_by(|a, b| a.0 == b.0) {
        for &(_, index) in group {
            ranks[index] = (2 * before + group.len()) as f64;
        }
        before += group.len();
    }
    ranks
}

/// Compute the Kendall tau correlation coefficient between two arrays.
///
/// The Kendall tau correlation coefficient measures the ordinal association
/// between two datasets. It's based on the number of concordant and discordant
/// pairs and is a non-parametric measure of correlation.
///
/// # Arguments
///
/// * `x` - First input array
/// * `y` - Second input array
/// * `method` - Optional method specification: "b" (default) or "c"
///
/// # Returns
///
/// The Kendall tau correlation coefficient
#[rustfmt::skip]
pub fn kendall_tau<F, D>(
    x: &ArrayBase<D, Ix1>,
    y: &ArrayBase<D, Ix1>,
    method: &str,
) -> StatsResult<F>
where
    F: Float + std::fmt::Debug + NumCast + std::iter::Sum<F> + std::fmt::Display,
    D: Data<Elem = F>,
    Ix1: Dimension,
{
    let score = kendall_score(x, y, method)?;
    Ok(F::from(score.tau).unwrap_or_else(F::nan))
}

/// Kendall's tau and what its test needs.
#[rustfmt::skip]
struct KendallScore {
    tau: f64,
    /// Concordant less discordant pairs
    difference: f64,
    /// The sizes of the groups of equal values in x and in y
    ties: [Vec<i128>; 2],
}

#[rustfmt::skip]
fn kendall_score<F, D>(
    x: &ArrayBase<D, Ix1>,
    y: &ArrayBase<D, Ix1>,
    method: &str,
) -> StatsResult<KendallScore>
where
    F: Float,
    D: Data<Elem = F>,
{
    // Validate method parameter
    if method != "b" && method != "c" {
        return Err(crate::error::StatsError::InvalidArgument(format!(
            "Method must be 'b' or 'c', got '{}'. Use 'b' for Kendall tau-b or 'c' for Kendall tau-c.",
            method
        )));
    }

    // Use standardized validation
    if x.is_empty() {
        return Err(ErrorMessages::empty_array("x"));
    }

    if y.is_empty() {
        return Err(ErrorMessages::empty_array("y"));
    }

    if x.len() != y.len() {
        return Err(ErrorMessages::length_mismatch("x", x.len(), "y", y.len()));
    }

    // Concordant less discordant pairs, and the pairs that are tied in neither, in x and in y
    let mut difference = 0_i64;
    let mut untied_x = 0_i64;
    let mut untied_y = 0_i64;

    for i in 0..x.len() {
        for j in (i + 1)..x.len() {
            let x_diff = x[j] - x[i];
            let y_diff = y[j] - y[i];

            let tied_x = x_diff.is_zero();
            let tied_y = y_diff.is_zero();
            untied_x += (!tied_x) as i64;
            untied_y += (!tied_y) as i64;
            if !tied_x && !tied_y {
                let concordant = x_diff.signum() == y_diff.signum();
                difference += if concordant { 1 } else { -1 };
            }
        }
    }

    if untied_x == 0 || untied_y == 0 {
        return Err(crate::error::StatsError::InvalidArgument(format!(
            "Cannot compute Kendall's tau-{method} when all values are tied in one variable. Ensure both variables have some variation.",
        )));
    }

    // A value that is no number is in no order with the others, and cannot be sorted.
    if x.iter().chain(y.iter()).any(|v| v.is_nan()) {
        return Ok(KendallScore {
            tau: f64::NAN,
            difference: f64::NAN,
            ties: [Vec::new(), Vec::new()],
        });
    }

    let ties = [tie_groups(x), tie_groups(y)];
    let difference = difference as f64;
    let tau = if method == "b" {
        // Kendall's tau-b (accounts for ties)
        difference / (untied_x as f64 * untied_y as f64).sqrt()
    } else {
        // Stuart's tau-c (more suitable for rectangular tables), with m the smaller number of
        // distinct values
        let n = x.len() as f64;
        let m = ties[0].len().min(ties[1].len()) as f64;
        2.0 * m * difference / (n * n * (m - 1.0))
    };

    Ok(KendallScore {
        tau,
        difference,
        ties,
    })
}

/// The sizes of the groups of equal values, single values included.
#[rustfmt::skip]
fn tie_groups<F: Float, D: Data<Elem = F>>(v: &ArrayBase<D, Ix1>) -> Vec<i128> {
    let mut sorted: Vec<F> = v.iter().copied().collect();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    sorted
        .chunk_by(|a, b| a == b)
        .map(|group| group.len() as i128)
        .collect()
}

/// Compute the partial correlation coefficient between two variables,
/// controlling for one or more additional variables.
///
/// Partial correlation measures the relationship between two variables
/// after controlling for the effects of one or more other variables.
///
/// # Arguments
///
/// * `x` - First input array
/// * `y` - Second input array
/// * `z` - Array of control variables (each column is a control variable)
///
/// # Returns
///
/// The partial correlation coefficient
#[rustfmt::skip]
pub fn partial_corr<F, D1, D2>(
    x: &ArrayBase<D1, Ix1>,
    y: &ArrayBase<D1, Ix1>,
    z: &ArrayBase<D2, Ix2>,
) -> StatsResult<F>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + 'static
        + scirs2_core::simd_ops::SimdUnifiedOps,
    D1: Data<Elem = F>,
    D2: Data<Elem = F>,
    Ix1: Dimension,
    Ix2: Dimension,
{
    partial_coefficient(x, y, z)
}

/// What the control variables, and a constant, leave of `x` and of `y`.
#[rustfmt::skip]
fn partial_residuals<F, D1, D2>(
    x: &ArrayBase<D1, Ix1>,
    y: &ArrayBase<D1, Ix1>,
    z: &ArrayBase<D2, Ix2>,
) -> StatsResult<(Vec<f64>, Vec<f64>)>
where
    F: Float,
    D1: Data<Elem = F>,
    D2: Data<Elem = F>,
{
    // Use standardized validation
    if x.is_empty() {
        return Err(ErrorMessages::empty_array("x"));
    }

    if y.is_empty() {
        return Err(ErrorMessages::empty_array("y"));
    }

    if x.len() != y.len() {
        return Err(ErrorMessages::length_mismatch("x", x.len(), "y", y.len()));
    }

    if x.len() != z.shape()[0] {
        return Err(ErrorMessages::length_mismatch(
            "x/y",
            x.len(),
            "z rows",
            z.shape()[0],
        ));
    }

    // Orthonormal vectors for the constant and the controls, one after the other.
    let mut basis = vec![vec![1.0 / (x.len() as f64).sqrt(); x.len()]];
    for control in z.columns() {
        let Some(rest) = left_by(&basis, control.iter()) else {
            return Err(crate::error::StatsError::InvalidArgument(
                "Coefficient matrix is singular and cannot be solved. Try regularization or check for linear dependencies.".to_string(),
            ));
        };
        basis.push(rest);
    }
    let x_rest = left_by(&basis, x.iter()).ok_or_else(zero_variance)?;
    let y_rest = left_by(&basis, y.iter()).ok_or_else(zero_variance)?;
    Ok((x_rest, y_rest))
}

/// What the projections on the orthonormal vectors `basis`, whose first one is constant, leave of
/// `v`, as a unit vector; `None` if that is no more than the rounding of the values.
#[rustfmt::skip]
fn left_by<'a, F>(basis: &[Vec<f64>], v: impl Iterator<Item = &'a F>) -> Option<Vec<f64>>
where
    F: Float + 'a,
{
    let v: Vec<f64> = v.map(|&v| to_f64(v)).collect();
    let norm = |v: &[f64]| v.iter().map(|a| a * a).sum::<f64>().sqrt();
    let (mut rest, size) = deviations(&v);
    let all = norm(&rest);
    // The second pass removes what the rounding of the first one leaves.
    for _ in 0..2 {
        for q in basis {
            let projection: f64 = q.iter().zip(&rest).map(|(a, b)| a * b).sum();
            for (r, a) in rest.iter_mut().zip(q) {
                *r -= projection * a;
            }
        }
    }
    let left = norm(&rest);
    if left <= 8.0 * to_f64(F::epsilon()) * (all + size * (v.len() as f64).sqrt()) {
        return None;
    }
    Some(rest.iter().map(|r| r / left).collect())
}

/// Calculates the partial correlation coefficient and p-value.
///
/// Partial correlation measures the relationship between two variables while controlling
/// for the effects of one or more other variables. It indicates the strength of the
/// relationship between two variables that would be observed if the control variables
/// were held constant.
///
/// This function also computes a p-value for testing the hypothesis of no partial correlation.
///
/// # Arguments
///
/// * `x` - First input data array
/// * `y` - Second input data array
/// * `z` - Array of control variables (each column is a control variable)
/// * `alternative` - The alternative hypothesis: "two-sided" (default), "less", or "greater"
///
/// # Returns
///
/// A tuple containing (partial correlation coefficient, p-value)
#[rustfmt::skip]
pub fn partial_corrr<F, D1, D2>(
    x: &ArrayBase<D1, Ix1>,
    y: &ArrayBase<D1, Ix1>,
    z: &ArrayBase<D2, Ix2>,
    alternative: &str,
) -> StatsResult<(F, F)>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + 'static
        + scirs2_core::simd_ops::SimdUnifiedOps,
    D1: Data<Elem = F>,
    D2: Data<Elem = F>,
{
    check_alternative(alternative)?;
    let (x_resid, y_resid) = partial_residuals(x, y, z)?;

    // Degrees of freedom: n - 2 less the number of control variables
    let df = x.len().saturating_sub(2 + z.shape()[1]);

    correlation_test(&x_resid, &y_resid, df, alternative).map(results)
}

/// Compute the point-biserial correlation coefficient between a binary variable and a continuous variable.
///
/// The point-biserial correlation is the Pearson correlation coefficient when one variable is binary.
///
/// # Arguments
///
/// * `binary` - Binary variable (should only contain 0 and 1)
/// * `continuous` - Continuous variable
///
/// # Returns
///
/// The point-biserial correlation coefficient
#[rustfmt::skip]
pub fn point_biserial<F, D>(
    binary: &ArrayBase<D, Ix1>,
    continuous: &ArrayBase<D, Ix1>,
) -> StatsResult<F>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + Send
        + Sync
        + scirs2_core::simd_ops::SimdUnifiedOps,
    D: Data<Elem = F>,
    Ix1: Dimension,
{
    let [binary, continuous] = point_biserial_samples(binary, continuous)?;

    // (mean1 - mean0) / std * sqrt(n1 n0 / n^2) is Pearson's coefficient of the two variables
    let corr = pearson_coefficient(&binary, &continuous)?;
    Ok(F::from(corr).unwrap_or_else(F::nan))
}

/// The two variables, once they are known to be a point-biserial problem.
#[rustfmt::skip]
fn point_biserial_samples<F, D>(
    binary: &ArrayBase<D, Ix1>,
    continuous: &ArrayBase<D, Ix1>,
) -> StatsResult<[Vec<f64>; 2]>
where
    F: Float + NumCast,
    D: Data<Elem = F>,
{
    // Check that arrays have the same length
    if binary.len() != continuous.len() {
        return Err(ErrorMessages::length_mismatch(
            "binary",
            binary.len(),
            "continuous",
            continuous.len(),
        ));
    }

    // Check that arrays are not empty
    if binary.is_empty() {
        return Err(ErrorMessages::empty_array("binary"));
    }

    // Verify that binary variable contains only 0 and 1
    for &val in binary.iter() {
        if val != F::zero() && val != F::one() {
            return Err(crate::error::StatsError::InvalidArgument(
                "Binary variable must contain only 0 and 1 values for point-biserial correlation."
                    .to_string(),
            ));
        }
    }

    let samples = [binary, continuous].map(|v| v.iter().map(|&v| to_f64(v)).collect::<Vec<f64>>());

    // Handle case where all values are the same
    if is_constant(&samples[0]) {
        return Err(crate::error::StatsError::InvalidArgument(
            "Binary variable must have at least one 0 and one 1 for meaningful correlation."
                .to_string(),
        ));
    }

    Ok(samples)
}

/// Calculates the point-biserial correlation coefficient and p-value.
///
/// The point-biserial correlation measures the relationship between a binary variable
/// and a continuous variable. It is mathematically equivalent to the Pearson correlation
/// when one of the variables is binary (coded as 0 and 1).
///
/// This function also computes a p-value for testing the hypothesis of no correlation.
///
/// # Arguments
///
/// * `binary` - Binary variable (should only contain 0 and 1)
/// * `continuous` - Continuous variable
/// * `alternative` - The alternative hypothesis: "two-sided" (default), "less", or "greater"
///
/// # Returns
///
/// A tuple containing (correlation coefficient, p-value)
#[rustfmt::skip]
pub fn point_biserialr<F, D>(
    binary: &ArrayBase<D, Ix1>,
    continuous: &ArrayBase<D, Ix1>,
    alternative: &str,
) -> StatsResult<(F, F)>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + Send
        + Sync
        + scirs2_core::simd_ops::SimdUnifiedOps,
    D: Data<Elem = F>,
{
    check_alternative(alternative)?;
    let [binary, continuous] = point_biserial_samples(binary, continuous)?;

    // t = r * sqrt((n-2)/(1-r^2)) follows a t-distribution with n-2 degrees of freedom
    let df = binary.len().saturating_sub(2);
    correlation_test(&binary, &continuous, df, alternative).map(results)
}

/// Calculates the Pearson correlation coefficient and p-value for testing non-correlation.
///
/// The Pearson correlation coefficient measures the linear relationship between two datasets.
/// It ranges from -1 to +1, where:
/// * +1 indicates a perfect positive linear correlation
/// * 0 indicates no linear correlation
/// * -1 indicates a perfect negative linear correlation
///
/// This function also computes a p-value that indicates the probability of observing a correlation
/// coefficient as extreme or more extreme, given that the true correlation is zero.
///
/// # Arguments
///
/// * `x` - First input data array
/// * `y` - Second input data array
/// * `alternative` - The alternative hypothesis: "two-sided" (default), "less", or "greater"
///
/// # Returns
///
/// A tuple containing (correlation coefficient, p-value)
#[rustfmt::skip]
pub fn pearsonr<F, D>(
    x: &ArrayBase<D, Ix1>,
    y: &ArrayBase<D, Ix1>,
    alternative: &str,
) -> StatsResult<(F, F)>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + scirs2_core::simd_ops::SimdUnifiedOps
        + 'static,
    D: Data<Elem = F>,
{
    // Use standardized validation
    if x.is_empty() {
        return Err(ErrorMessages::empty_array("x"));
    }

    if y.is_empty() {
        return Err(ErrorMessages::empty_array("y"));
    }

    if x.len() != y.len() {
        return Err(ErrorMessages::length_mismatch("x", x.len(), "y", y.len()));
    }

    let n = x.len();

    // Need at least 2 observations
    if n < 2 {
        return Err(ErrorMessages::insufficientdata(
            "correlation analysis",
            2,
            n,
        ));
    }

    check_alternative(alternative)?;

    // Under the null hypothesis of no correlation, the test statistic
    // t = r * sqrt(df/(1-r^2)) follows a t-distribution with n-2 degrees of
    // freedom. For n=2 the coefficient is always -1 or 1, and the p-value 1.
    let [x, y] = [x, y].map(|v| v.iter().map(|&v| to_f64(v)).collect::<Vec<f64>>());
    correlation_test(&x, &y, n - 2, alternative).map(results)
}

/// Calculates the Spearman rank correlation coefficient and p-value.
///
/// The Spearman rank correlation coefficient is a non-parametric measure of rank correlation
/// (statistical dependence between the rankings of two variables). It assesses how well the
/// relationship between two variables can be described using a monotonic function.
///
/// This function also computes a p-value for testing the hypothesis of no correlation.
///
/// # Arguments
///
/// * `x` - First input data array
/// * `y` - Second input data array
/// * `alternative` - The alternative hypothesis: "two-sided" (default), "less", or "greater"
///
/// # Returns
///
/// A tuple containing (correlation coefficient, p-value)
#[rustfmt::skip]
pub fn spearmanr<F, D>(
    x: &ArrayBase<D, Ix1>,
    y: &ArrayBase<D, Ix1>,
    alternative: &str,
) -> StatsResult<(F, F)>
where
    F: Float
        + std::fmt::Debug
        + NumCast
        + std::iter::Sum<F>
        + std::fmt::Display
        + scirs2_core::simd_ops::SimdUnifiedOps
        + 'static,
    D: Data<Elem = F>,
{
    check_alternative(alternative)?;
    let [x_ranks, y_ranks] = ranks_of_both(x, y)?;

    // t = rho * sqrt((n-2)/(1-rho^2)) has approximately a t-distribution with n-2 degrees
    // of freedom under the null hypothesis; the approximation works well for n > 10.
    let df = x.len().saturating_sub(2);
    correlation_test(&x_ranks, &y_ranks, df, alternative).map(results)
}

/// Calculates the Kendall tau rank correlation coefficient and p-value.
///
/// The Kendall tau rank correlation coefficient measures the ordinal association
/// between two variables. It assesses the similarity of the orderings when ranked
/// by each quantity, based on the number of concordant and discordant pairs.
///
/// This function also computes a p-value for testing the hypothesis of no correlation.
///
/// # Arguments
///
/// * `x` - First input data array
/// * `y` - Second input data array
/// * `method` - The calculation method: "b" (default) or "c"
/// * `alternative` - The alternative hypothesis: "two-sided" (default), "less", or "greater"
///
/// # Returns
///
/// A tuple containing (correlation coefficient, p-value)
#[rustfmt::skip]
pub fn kendalltau<F, D>(
    x: &ArrayBase<D, Ix1>,
    y: &ArrayBase<D, Ix1>,
    method: &str,
    alternative: &str,
) -> StatsResult<(F, F)>
where
    F: Float + std::fmt::Debug + NumCast + std::iter::Sum<F> + std::fmt::Display,
    D: Data<Elem = F>,
{
    check_alternative(alternative)?;
    let score = kendall_score(x, y, method)?;

    // The variance of the score S (concordant less discordant pairs) under the null hypothesis,
    // for t and u the sizes of the groups of equal values in x and y (Kendall, Rank
    // Correlation Methods, chapter 4):
    //
    // (n (n-1) (2n+5) - sum t (t-1) (2t+5) - sum u (u-1) (2u+5)) / 18
    //     + sum t (t-1) (t-2) sum u (u-1) (u-2) / (9 n (n-1) (n-2))
    //     + sum t (t-1) sum u (u-1) / (2 n (n-1))
    let n = x.len() as i128;
    let [t, u] = &score.ties;
    let sum = |groups: &[i128], term: fn(i128) -> i128| groups.iter().map(|&t| term(t)).sum();
    let pairs = |t: i128| t * (t - 1);
    let triples = |t: i128| t * (t - 1) * (t - 2);
    let weighted = |t: i128| t * (t - 1) * (2 * t + 5);
    let untied: i128 = weighted(n) - sum(t, weighted) - sum(u, weighted);
    let product = |term: fn(i128) -> i128| {
        let [a, b]: [i128; 2] = [sum(t, term), sum(u, term)];
        a as f64 * b as f64
    };
    let mut variance = untied as f64 / 18.0 + product(pairs) / (2 * pairs(n)) as f64;
    if n > 2 {
        variance += product(triples) / (9 * triples(n)) as f64;
    }

    // S / sqrt(variance) is approximately normal; the approximation works well for n >= 10.
    // tau-b and tau-c are multiples of S, so they share this test.
    let z = score.difference / variance.sqrt();
    let p_value = match alternative {
        "less" => scirs2_core::numeric::erf::norm_cdf(z),
        "greater" => scirs2_core::numeric::erf::norm_sf(z),
        _ => 2.0 * scirs2_core::numeric::erf::norm_sf(z.abs()),
    };

    Ok(results((score.tau, p_value)))
}
