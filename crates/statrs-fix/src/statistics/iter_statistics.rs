//! The geometric and the harmonic mean with a compensated sum (findings 118 and 286).

use crate::distribution::internal::two_sum;
use crate::statistics::Statistics;
use core::borrow::Borrow;

#[rustfmt::skip]
impl<T> Statistics<f64> for T
where
    T: IntoIterator,
    T::Item: Borrow<f64>,
{
    /// Verified accuracy: a relative error of at most 1.4e-13 for up to 1e6 values anywhere in
    /// the range of `f64`, most of it from the rounded logarithm of the result.
    fn geometric_mean(self) -> f64 {
        // The rounding errors of the sum of the logarithms are added up beside it
        // (Neumaier's compensated sum), or they would grow with the number of entries.
        let mut i = 0.0;
        let mut sum = 0.0;
        let mut errors = 0.0;
        for x in self {
            i += 1.0;
            let (next, error) = two_sum(sum, x.borrow().ln());
            sum = next;
            errors += error;
        }
        // An entry of 0 or infinity makes the sum infinite, and its errors NaN.
        if sum.is_finite() {
            sum += errors;
        }
        if i > 0.0 { (sum / i).exp() } else { f64::NAN }
    }

    /// Verified accuracy: a relative error of at most 3e-16 for up to 1e6 values anywhere in
    /// the range of `f64`.
    fn harmonic_mean(self) -> f64 {
        // The rounding errors are added up beside the sum, as for the geometric mean.
        // The reciprocals are scaled by a power of two each side of 1, as those of the
        // smallest numbers, or their sum, would overflow and those of the largest numbers
        // are subnormal.
        const SCALE: f64 = 340282366920938463463374607431768211456.0;
        let mut i = 0.0;
        let mut large = (0.0, 0.0);
        let mut small = (0.0, 0.0);
        for x in self {
            i += 1.0;

            let borrow = *x.borrow();
            if borrow < 0f64 {
                return f64::NAN;
            }
            let (sum, term) = if borrow < 1.0 {
                (&mut small, 1.0 / SCALE / borrow)
            } else {
                (&mut large, SCALE / borrow)
            };
            let (next, error) = two_sum(sum.0, term);
            *sum = (next, sum.1 + error);
        }
        if i == 0.0 {
            f64::NAN
        } else if small.0 == 0.0 {
            i / (large.0 + large.1) * SCALE
        } else if small.0.is_infinite() {
            // An entry is 0.
            i / small.0
        } else {
            let (sum, error) = (large.0 / SCALE / SCALE, large.1 / SCALE / SCALE);
            (i / SCALE) / ((small.0 + sum) + (small.1 + error))
        }
    }
}
