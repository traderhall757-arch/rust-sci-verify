//! `sci_rs::stats` with the fix: `mean`, `variance`, `stdev` and `zscore`.
//! The patch also changes `autocorr`, `rmssd`, `median` (finding 106, "Fix") and
//! `autocorr_fast32` (finding 261), which have no reference dataset and are not copied.

use std::borrow::Borrow;
use std::iter::Sum;
use std::ops::Add;

use num_traits::{Float, Num, NumCast};

/// The sum of `values` and their number, compensated for the rounding error
/// of each addition (Kahan, "Further remarks on reducing truncation errors",
/// Commun. ACM 8, 1965).
#[rustfmt::skip]
fn compensated_sum<T, I>(values: I) -> (T, usize)
where
    T: Num + Copy,
    I: Iterator<Item = T>,
{
    let mut count = 0;
    let (mut plain, mut sum, mut error) = (T::zero(), T::zero(), T::zero());
    for value in values {
        plain = plain + value;
        let corrected = value - error;
        let next = sum + corrected;
        error = (next - sum) - corrected;
        sum = next;
        count += 1;
    }
    // An infinite sum has no error to take off, and turns into NaN here.
    (if sum == sum { sum } else { plain }, count)
}

/// The mean of `y` and the number of its values: for floating-point numbers
/// a compensated sum divided by the number, within 3e-16 of the true mean,
/// relative to mean |y| (finding 106, "Fix"); for integers the plain sum,
/// divided as integers. (0, 0) for no values.
#[rustfmt::skip]
pub fn mean<YI, F>(y: YI) -> (F, usize)
where
    F: Num + NumCast + Default + Copy + Add,
    YI: Iterator,
    YI::Item: Borrow<F>,
{
    let (sum, count) = compensated_sum(y.map(|yi| *yi.borrow()));
    if count > 0 {
        (sum / F::from(count).unwrap(), count)
    } else {
        Default::default()
    }
}

/// The largest whole number `e` with `2^e <= |v|`, for a finite `v` other
/// than 0.
#[rustfmt::skip]
fn exponent<F: Float>(v: F) -> i32 {
    let (mantissa, exponent, _) = v.integer_decode();
    exponent as i32 + 63 - mantissa.leading_zeros() as i32
}

/// What the deviations of a sample from its mean need: a power of 2 that
/// brings the largest value to about 1, the mean as a rounded value and what
/// it lacks, both times that power, and the mean square of the deviations
/// (Chan, Golub and LeVeque, "Algorithms for computing the sample variance",
/// The American Statistician 37, 1983).
#[rustfmt::skip]
struct Centered<F> {
    scale: F,
    /// The mean, times `scale`: a rounded value and what it lacks.
    mean: F,
    correction: F,
    /// The mean square of the deviations.
    variance: F,
    count: usize,
}

#[rustfmt::skip]
impl<F: Float> Centered<F> {
    fn new<YI>(y: YI) -> Self
    where
        YI: Iterator + Clone,
        YI::Item: Borrow<F>,
    {
        let (largest, count) = y.clone().fold((F::zero(), 0), |(largest, count), yi| {
            (largest.max(yi.borrow().abs()), count + 1)
        });
        let power = (-exponent(largest)).min(exponent(F::max_value()));
        let n = F::from(count).unwrap();
        let mut centered = Self {
            scale: (F::one() + F::one()).powi(power),
            mean: F::zero(),
            correction: F::zero(),
            variance: F::zero(),
            count,
        };
        let mean_deviation = |centered: &Self| {
            compensated_sum(y.clone().map(|yi| centered.deviation(*yi.borrow()))).0 / n
        };
        // The second step corrects the last places, so that the mean of equal
        // values is that value and every deviation is 0.
        for _ in 0..2 {
            centered.mean = centered.mean + mean_deviation(&centered);
        }
        centered.correction = mean_deviation(&centered);
        let squares = y.map(|yi| centered.deviation(*yi.borrow()).powi(2));
        centered.variance = compensated_sum(squares).0 / n;
        centered
    }

    fn deviation(&self, value: F) -> F {
        value * self.scale - self.mean - self.correction
    }
}

/// The population variance (the mean square of the deviations from the mean)
/// and the number of values; (0, 0) for no values, NaN for values that are
/// not finite. Within 5e-16 relative (finding 106, "Fix").
#[rustfmt::skip]
pub fn variance<YI, F>(y: YI) -> (F, usize)
where
    F: Float + Default + Sum,
    YI: Iterator + Clone,
    YI::Item: Borrow<F>,
{
    match Centered::new(y) {
        Centered { count: 0, .. } => Default::default(),
        c => (c.variance / c.scale / c.scale, c.count),
    }
}

/// The population standard deviation and the number of values, as
/// [`variance`]. Within 4e-16 relative (finding 106, "Fix"), also where the
/// variance overflows or underflows.
#[rustfmt::skip]
pub fn stdev<YI, F>(y: YI) -> (F, usize)
where
    F: Float + Default + Sum,
    YI: Iterator + Clone,
    YI::Item: Borrow<F>,
{
    match Centered::new(y) {
        Centered { count: 0, .. } => Default::default(),
        c => (c.variance.sqrt() / c.scale, c.count),
    }
}

/// The standard scores (x_i - mean) / sd with the population standard
/// deviation, as `scipy.stats.zscore(x)`; NaN for constant values and for
/// values that are not finite.
///
/// Within 3e-16 of the reference on `zscore` and `zscore_offset`, relative to
/// max(|value|, scale).
#[rustfmt::skip]
pub fn zscore<YI, F>(y: YI) -> impl Iterator<Item = F>
where
    F: Float + Default + Copy + Add + Sum,
    YI: Iterator + Clone,
    YI::Item: Borrow<F>,
{
    let centered = Centered::new(y.clone());
    let standard_deviation = centered.variance.sqrt();
    y.map(move |yi| centered.deviation(*yi.borrow()) / standard_deviation)
}

#[cfg(test)]
mod tests {
    use super::exponent;

    /// The scale needs the exponent of every size, normal or not.
    #[test]
    fn exponents() {
        let powers = [(1.0, 0), (1.9, 0), (2.0, 1), (0.1, -4), (f64::MAX, 1023)];
        for (v, e) in powers {
            assert_eq!(exponent(v), e, "{v}");
            assert_eq!(exponent(-v), e, "-{v}");
        }
        assert_eq!(exponent(f64::MIN_POSITIVE), -1022);
        assert_eq!(exponent(5e-324), -1074);
        assert_eq!(exponent(f32::MAX), 127);
        assert_eq!(exponent(3.0f32), 1);
    }
}
