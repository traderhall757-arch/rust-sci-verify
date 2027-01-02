//! Skewness and kurtosis.

use u_numflow::stats::kahan_sum;

/// Computes Fisher's adjusted sample skewness (G₁) with bias correction.
///
/// # Formula
/// ```text
/// G₁ = [√(n(n−1)) / (n−2)] × (m₃ / m₂^{3/2})
/// ```
/// where `m₂`, `m₃` are the biased second and third central moments.
///
/// This matches Excel `SKEW()` and `scipy.stats.skew(bias=False)`.
///
/// # Algorithm
/// Adjusts `g₁` of [`skewness_moment`], which takes the data in units of their own size
/// and the deviations from their mean without its rounding error, so neither
/// the scale of the data nor their distance from zero costs digits.
///
/// Reference: Joanes & Gill (1998), "Comparing measures of sample skewness
/// and kurtosis", *The Statistician* 47(1), pp. 183–189 (their `G₁`).
///
/// See [`skewness_moment`] for the uncorrected `g₁` that published moment
/// formulas and SciPy/R/statsmodels use.
///
/// # Complexity
/// Time: O(n), Space: O(n)
///
/// # Returns
/// - `None` if `data.len() < 3`, data contains NaN/Inf, or all values are equal.
///
/// # Examples
/// ```
/// use u_numflow_fix::stats::skewness;
/// // Symmetric data → skewness = 0
/// let sym = [1.0, 2.0, 3.0, 4.0, 5.0];
/// assert!(skewness(&sym).unwrap().abs() < 1e-14);
///
/// // Right-skewed data → positive skewness
/// let right = [1.0, 2.0, 3.0, 4.0, 50.0];
/// assert!(skewness(&right).unwrap() > 0.0);
/// ```
pub fn skewness(data: &[f64]) -> Option<f64> {
    let g1 = skewness_moment(data)?;
    let nf = data.len() as f64;
    Some((nf * (nf - 1.0)).sqrt() / (nf - 2.0) * g1)
}

/// Computes Fisher's excess kurtosis (G₂) with bias correction.
///
/// # Formula
/// ```text
/// G₂ = [n(n+1) / ((n−1)(n−2)(n−3))] × Σ[(xᵢ−x̄)/s]⁴ − [3(n−1)² / ((n−2)(n−3))]
/// ```
/// where `s` is the sample standard deviation (n−1 denominator).
///
/// This matches Excel `KURT()` and `scipy.stats.kurtosis(bias=False)`.
/// Returns **0** for a normal distribution, positive for heavy tails
/// (leptokurtic), negative for light tails (platykurtic).
///
/// # Algorithm
/// Adjusts `g₂` of [`kurtosis_moment`], which takes the data in units of their own size
/// and the deviations from their mean without its rounding error, so neither
/// the scale of the data nor their distance from zero costs digits.
///
/// Reference: Joanes & Gill (1998), "Comparing measures of sample skewness
/// and kurtosis", *The Statistician* 47(1), pp. 183–189.
///
/// # Complexity
/// Time: O(n), Space: O(n)
///
/// # Returns
/// - `None` if `data.len() < 4`, data contains NaN/Inf, or all values are equal.
///
/// # Examples
/// ```
/// use u_numflow_fix::stats::kurtosis;
/// // Uniform-ish data → negative excess kurtosis
/// let data = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0];
/// let k = kurtosis(&data).unwrap();
/// assert!(k < 0.0); // platykurtic
/// ```
pub fn kurtosis(data: &[f64]) -> Option<f64> {
    let g2 = kurtosis_moment(data)?;
    let nf = data.len() as f64;
    Some((nf - 1.0) * ((nf + 1.0) * g2 + 6.0) / ((nf - 2.0) * (nf - 3.0)))
}

/// Computes the moment coefficient of skewness, `g₁`.
///
/// # Formula
/// ```text
/// g₁ = m₃ / m₂^(3/2),   mₖ = Σ(xᵢ − x̄)ᵏ / n
/// ```
///
/// This is the sample skewness with no bias correction -- the `b₁` of the
/// classical moment tests and SciPy's `skew(bias=True)`. [`skewness`] returns
/// the bias-adjusted `G₁` that Excel's `SKEW()` reports; the two differ by a
/// factor of `√(n(n−1))/(n−2)`, which is 8 % at n = 20 and still 1 % at n = 150.
///
/// Reach for this one when a published formula is written in moment ratios --
/// Jarque-Bera, D'Agostino's K² -- or when matching SciPy, R's `e1071::skewness`
/// type 1, or statsmodels. Reach for [`skewness`] when reporting a descriptive
/// statistic next to one of those spreadsheets.
///
/// Reference: Joanes & Gill (1998), "Comparing measures of sample skewness
/// and kurtosis", *The Statistician* 47(1), pp. 183-189 (their `g₁`).
///
/// # Complexity
/// Time: O(n), Space: O(n)
///
/// # Returns
/// - `None` if `data.len() < 3`, data contains NaN/Inf, or all values are equal.
///
/// # Examples
/// ```
/// use u_numflow_fix::stats::{skewness, skewness_moment};
///
/// let right = [1.0, 2.0, 3.0, 4.0, 50.0];
/// let g1 = skewness_moment(&right).unwrap();
/// let big_g1 = skewness(&right).unwrap();
/// assert!(g1 > 0.0 && big_g1 > g1, "the adjustment only ever inflates");
/// ```
pub fn skewness_moment(data: &[f64]) -> Option<f64> {
    let (_, m2, m3, _) = central_moments(data, 3)?;
    Some(m3 / m2.powf(1.5))
}

/// Computes the moment coefficient of excess kurtosis, `g₂`.
///
/// # Formula
/// ```text
/// g₂ = m₄ / m₂² − 3,   mₖ = Σ(xᵢ − x̄)ᵏ / n
/// ```
///
/// This is the sample excess kurtosis with no bias correction -- the `b₂ − 3`
/// of the classical moment tests and SciPy's `kurtosis(bias=True)`.
/// [`kurtosis`] returns the bias-adjusted `G₂` that Excel's `KURT()` reports.
/// The two are related by `G₂ = (n−1)·((n+1)·g₂ + 6) / ((n−2)(n−3))`, so they
/// disagree even on the sign for a mildly platykurtic sample: at n = 20,
/// `g₂ = −0.3` comes back as `G₂ = −0.02`.
///
/// Same choice as [`skewness_moment`]: this one for a published formula written
/// in moment ratios or for agreeing with SciPy/R/statsmodels, [`kurtosis`] for
/// a descriptive statistic beside a spreadsheet.
///
/// Reference: Joanes & Gill (1998), *The Statistician* 47(1) (their `g₂`).
///
/// # Complexity
/// Time: O(n), Space: O(n)
///
/// # Returns
/// - `None` if `data.len() < 4`, data contains NaN/Inf, or all values are equal.
///
/// # Examples
/// ```
/// use u_numflow_fix::stats::kurtosis_moment;
///
/// // Uniform-ish data is platykurtic: excess kurtosis below zero.
/// let flat: Vec<f64> = (1..=40).map(|i| i as f64).collect();
/// assert!(kurtosis_moment(&flat).unwrap() < 0.0);
/// ```
pub fn kurtosis_moment(data: &[f64]) -> Option<f64> {
    let (_, m2, _, m4) = central_moments(data, 4)?;
    Some(m4 / (m2 * m2) - 3.0)
}

/// Central moments `(m₁ = 0, m₂, m₃, m₄)`, to the order asked for, in units of
/// powers of the largest deviation, rounded to a power of two: what is built
/// on them are ratios, which do not depend on the unit.
///
/// The deviations are divided by that unit, because their powers overflow or
/// underflow for data far from 1 in size. And they are taken from the mean in
/// two steps, because the mean is rounded: the first step leaves deviations
/// whose own mean is what the rounded one lacks.
///
/// Returns `None` on the same conditions every estimator built on it refuses:
/// too few points for `order`, a non-finite value, or no spread at all.
fn central_moments(data: &[f64], order: usize) -> Option<(f64, f64, f64, f64)> {
    let n = data.len();
    if n < order {
        return None;
    }
    if !data.iter().all(|x| x.is_finite()) {
        return None;
    }
    // Compared as they are: the rounded mean of equal values can differ from them.
    if data.iter().all(|x| *x == data[0]) {
        return None;
    }
    let nf = n as f64;
    // In their own unit the values have a sum that does not overflow.
    let data = in_own_unit(data);
    let mean = kahan_sum(&data) / nf;
    let near: Vec<f64> = data.iter().map(|x| x - mean).collect();
    let rest = kahan_sum(&near) / nf;
    let deviations = in_own_unit(&near.iter().map(|d| d - rest).collect::<Vec<_>>());
    let moment = |k| kahan_sum(&deviations.iter().map(|d| d.powi(k)).collect::<Vec<_>>()) / nf;
    Some((0.0, moment(2), moment(3), moment(4)))
}

/// The values divided by a power of two near the largest one in size, which is
/// exact. One of them is not zero.
fn in_own_unit(data: &[f64]) -> Vec<f64> {
    let largest = data.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let unit = largest.log2().floor().exp2();
    data.iter().map(|x| x / unit).collect()
}
