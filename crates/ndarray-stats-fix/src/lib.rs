//! Items of ndarray-stats 0.7.0 with the fix in `fixes/ndarray-stats/` applied, so the harness can verify them before
//! they are offered upstream. Root causes and evidence: `findings/180-ndarray-stats-skewness-correction.md`,
//! `findings/181-ndarray-stats-skewness-extreme-size.md` and `findings/182-ndarray-stats-geometric-mean.md`.
//!
//! The patch changes:
//! - the correction for the rounded mean takes the binomial coefficients of the right order;
//! - the deviations are in units of a power of two near the largest one, so that their powers neither overflow nor
//!   underflow, and the moments of constant data are exactly 0, which makes skewness and kurtosis NaN;
//! - the sums keep their rounding errors.
//!
//! [`SummaryStatisticsExt`] here has only the five methods that the patch changes.
//!
//! **Source and license.** The items listed in `Cargo.toml` under `[package.metadata.rsv.fix.items]` are copied verbatim
//! from ndarray-stats 0.7.0 (<https://github.com/rust-ndarray/ndarray-stats>, the crates.io source) after applying the
//! patch. ndarray-stats is licensed MIT or Apache-2.0 (`LICENSE-MIT-ndarray-stats`, and the repository's
//! `LICENSE-APACHE`). The patch itself is written here; the compensated sum is Neumaier's (Z. Angew. Math. Mech. 54
//! (1974) 39-51).
//!
//! **Verified accuracy** (`reports/ndarray-stats-fix-0.1.0.md`): every point, worst error 1e-15 for the moments, 1.5e-14 for geometric means of ordinary data and 1.4e-13 for data that
//! span 600 orders of magnitude. Off the grid: findings 180 to 182, "Fix".
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`.

use ndarray::{ArrayBase, ArrayRef, Data, Dimension};
use ndarray_stats::errors::EmptyInput;
use num_integer::IterBinomial;
use num_traits::{Float, FromPrimitive};

/// The methods of `ndarray_stats::SummaryStatisticsExt` that the patch changes.
pub trait SummaryStatisticsExt<A, D>
where
    D: Dimension,
{
    /// The n-th root of the product of the values.
    fn geometric_mean(&self) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive;

    /// The fourth central moment over the square of the second one.
    fn kurtosis(&self) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive;

    /// The third central moment over the cube of the standard deviation.
    fn skewness(&self) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive;

    /// The mean of the powers of the deviations from the mean.
    fn central_moment(&self, order: u16) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive;

    /// The central moments of the orders 0 to `order`.
    fn central_moments(&self, order: u16) -> Result<Vec<A>, EmptyInput>
    where
        A: Float + FromPrimitive;
}

impl<A, D> SummaryStatisticsExt<A, D> for ArrayRef<A, D>
where
    D: Dimension,
{
    #[rustfmt::skip]
    fn geometric_mean(&self) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive,
    {
        if self.is_empty() {
            return Err(EmptyInput);
        }
        // The exponential turns an absolute error of the mean of the logarithms into a relative
        // error, so the rounding errors of a long plain sum would show.
        let n_elements =
            A::from_usize(self.len()).expect("Converting number of elements to `A` must not fail.");
        Ok((compensated_sum(self.iter().map(|x| x.ln())) / n_elements).exp())
    }

    #[rustfmt::skip]
    fn kurtosis(&self) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive,
    {
        // The ratio does not depend on the unit.
        let (central_moments, _) = scaled_central_moments(self, 4)?;
        Ok(central_moments[4] / central_moments[2].powi(2))
    }

    #[rustfmt::skip]
    fn skewness(&self) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive,
    {
        // The ratio does not depend on the unit.
        let (central_moments, _) = scaled_central_moments(self, 3)?;
        Ok(central_moments[3] / central_moments[2].sqrt().powi(3))
    }

    #[rustfmt::skip]
    fn central_moment(&self, order: u16) -> Result<A, EmptyInput>
    where
        A: Float + FromPrimitive,
    {
        let (central_moments, unit) = scaled_central_moments(self, order)?;
        Ok(times_power(
            central_moments[usize::from(order)],
            unit,
            order,
        ))
    }

    #[rustfmt::skip]
    fn central_moments(&self, order: u16) -> Result<Vec<A>, EmptyInput>
    where
        A: Float + FromPrimitive,
    {
        // We only go through the array once per order, and then reuse the results to compute all
        // the required moments.
        let (central_moments, unit) = scaled_central_moments(self, order)?;
        Ok(central_moments
            .into_iter()
            .zip(0..)
            .map(|(moment, k)| times_power(moment, unit, k))
            .collect())
    }
}

/// Returns the central moments up to *order*, with the data in a unit that it returns too: the
/// *k*-th one is in units of the *k*-th power of it.
///
/// The unit is a power of two near the largest deviation, so that no power of a deviation
/// overflows or underflows, whatever the scale of the data. For constant data all of them but the
/// 0th are exactly 0.
///
/// **Panics** if `A::from_usize()` fails to convert the number of elements in the array.
#[rustfmt::skip]
fn scaled_central_moments<A, D>(a: &ArrayRef<A, D>, order: u16) -> Result<(Vec<A>, A), EmptyInput>
where
    A: Float + FromPrimitive,
    D: Dimension,
{
    let first = *a.first().ok_or(EmptyInput)?;
    let mut central_moments = vec![A::zero(); usize::from(order) + 1];
    central_moments[0] = A::one();
    if order < 2 || a.iter().all(|&x| x == first) {
        return Ok((central_moments, A::one()));
    }

    // In units of their own size the sum of the data does not overflow. Dividing by a power of
    // two is exact.
    let data_unit = power_of_two_near(a.iter());
    let scaled = a.mapv(|x| x / data_unit);
    let n_elements =
        A::from_usize(a.len()).expect("Converting number of elements to `A` must not fail");
    let mean = compensated_sum(scaled.iter().copied()) / n_elements;
    let deviations = scaled.mapv_into(|x| x - mean);
    let unit = power_of_two_near(deviations.iter());
    let shifted_moments = moments(deviations.mapv_into(|x| x / unit), order);

    // The mean is rounded; the first moment is what it lacks.
    let correction_term = -shifted_moments[1];
    for k in 2..=usize::from(order) {
        let coefficients = central_moment_coefficients(&shifted_moments[..=k]);
        central_moments[k] = horner_method(coefficients, correction_term);
    }
    Ok((central_moments, data_unit * unit))
}

/// A power of two near the largest absolute value, or 1 if that is 0 or not finite.
#[rustfmt::skip]
fn power_of_two_near<'a, A>(values: impl Iterator<Item = &'a A>) -> A
where
    A: Float + 'a,
{
    let largest = values.fold(A::zero(), |largest, x| largest.max(x.abs()));
    if largest == A::zero() || !largest.is_finite() {
        return A::one();
    }
    largest.log2().floor().exp2()
}

/// `value * unit^k`, one factor at a time: the power alone can overflow where the product does
/// not.
#[rustfmt::skip]
fn times_power<A>(value: A, unit: A, k: u16) -> A
where
    A: Float,
{
    (0..k).fold(value, |product, _| product * unit)
}

/// The sum with the rounding error of every step put back at the end (Neumaier, Z. Angew. Math.
/// Mech. 54 (1974) 39-51), so that its error does not grow with the number of values.
#[rustfmt::skip]
fn compensated_sum<A>(values: impl Iterator<Item = A>) -> A
where
    A: Float,
{
    let mut sum = A::zero();
    let mut rest = A::zero();
    for x in values {
        let total = sum + x;
        // An infinite sum has no rounding error.
        if total.is_finite() {
            let error = if sum.abs() >= x.abs() {
                (sum - total) + x
            } else {
                (x - total) + sum
            };
            rest = rest + error;
        }
        sum = total;
    }
    sum + rest
}

/// Returns a vector containing all moments of the array elements up to
/// *order*, where the *p*-th moment is defined as:
///
/// ```text
/// 1  n
/// ―  ∑ xᵢᵖ
/// n i=1
/// ```
///
/// The returned moments are ordered by power magnitude: 0th moment, 1st moment, etc.
///
/// **Panics** if `A::from_usize()` fails to convert the number of elements in the array.
#[rustfmt::skip]
fn moments<A, S, D>(a: ArrayBase<S, D>, order: u16) -> Vec<A>
where
    A: Float + FromPrimitive,
    S: Data<Elem = A>,
    D: Dimension,
{
    let n_elements =
        A::from_usize(a.len()).expect("Converting number of elements to `A` must not fail");
    let order = i32::from(order);

    // When k=0, we are raising each element to the 0th power
    // No need to waste CPU cycles going through the array
    let mut moments = vec![A::one()];

    if order >= 1 {
        // When k=1, we don't need to raise elements to the 1th power (identity)
        moments.push(compensated_sum(a.iter().copied()) / n_elements)
    }

    for k in 2..=order {
        moments.push(compensated_sum(a.iter().map(|x| x.powi(k))) / n_elements)
    }
    moments
}

/// Returns the coefficients in the polynomial expression to compute the *p*th
/// central moment as a function of the sample mean.
///
/// It takes as input all moments up to order *p*, ordered by power magnitude, so the *moments*
/// array has *p* + 1 elements.
#[rustfmt::skip]
fn central_moment_coefficients<A>(moments: &[A]) -> Vec<A>
where
    A: Float + FromPrimitive,
{
    let order = moments.len() - 1;
    IterBinomial::new(order)
        .zip(moments.iter().rev())
        .map(|(binom, &moment)| A::from_usize(binom).unwrap() * moment)
        .collect()
}

/// Uses [Horner's method] to evaluate a polynomial with a single indeterminate.
///
/// Coefficients are expected to be sorted by ascending order
/// with respect to the indeterminate's exponent.
///
/// If the array is empty, `A::zero()` is returned.
///
/// Horner's method can evaluate a polynomial of order *n* with a single indeterminate
/// using only *n-1* multiplications and *n-1* sums - in terms of number of operations,
/// this is an optimal algorithm for polynomial evaluation.
///
/// [Horner's method]: https://en.wikipedia.org/wiki/Horner%27s_method
#[rustfmt::skip]
fn horner_method<A>(coefficients: Vec<A>, indeterminate: A) -> A
where
    A: Float,
{
    let mut result = A::zero();
    for coefficient in coefficients.into_iter().rev() {
        result = coefficient + indeterminate * result
    }
    result
}
