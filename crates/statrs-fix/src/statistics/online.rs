//! The online moments with a skewness from exact sums of powers (finding 102).

use crate::distribution::internal::two_sum;

/// Single-pass accumulator for the mean, the variance and the skewness, as
/// `statrs::statistics::OnlineMoments` but with the patched skewness.
#[rustfmt::skip]
pub struct OnlineMoments<const ORDER: usize> {
    /// The number of observations.
    pub count: u64,
    /// The mean and, from order 2 on, the sum of squared deviations from it.
    /// The third moment is in `powers`.
    m: [f64; ORDER],
    /// Kept from order 3 on.
    powers: PowerSums,
}

#[rustfmt::skip]
impl<const ORDER: usize> Default for OnlineMoments<ORDER> {
    fn default() -> Self {
        Self {
            count: 0,
            m: [0.0; ORDER],
            powers: PowerSums::default(),
        }
    }
}

#[rustfmt::skip]
impl OnlineMoments<3> {
    /// The mean, or `None` without observations.
    pub fn mean(&self) -> Option<f64> {
        if self.count == 0 {
            None
        } else {
            Some(self.m[0])
        }
    }

    /// The sample variance (divided by `n - 1`), or `None` for fewer than two observations.
    pub fn variance(&self) -> Option<f64> {
        if self.count < 2 {
            None
        } else {
            Some(self.m[1] / (self.count - 1) as f64)
        }
    }

    /// The skewness `m3 / m2^(3/2)`, or `None` for fewer than two observations; NaN if all
    /// observations are equal. Verified accuracy: against exact moments, a relative error of
    /// at most 4e-16 for finite data of every size and position.
    pub fn skewness(&self) -> Option<f64> {
        if self.count < 2 {
            None
        } else {
            Some(self.powers.skewness(self.count))
        }
    }
}

/// The accumulator with a skewness.
pub type OnlineSkewness = OnlineMoments<3>;

#[rustfmt::skip]
impl<const ORDER: usize> crate::statistics::Accumulate for OnlineMoments<ORDER> {
    fn push(mut self, x: f64) -> Self {
        self.count += 1;
        let n = self.count as f64;

        // Welford / Pebay (2008) central moment update. Update order: M2
        // before mean. The third moment does not come from the rounded mean,
        // whose error would enter it to first order.
        let delta = x - self.m[0];
        let delta_n = delta / n;
        let new_mean = self.m[0] + delta_n;
        let delta2 = x - new_mean;

        if let Some(m2) = self.m.get_mut(1) {
            *m2 += delta * delta2;
        }
        if ORDER > 2 {
            self.powers.push(self.count, x);
        }

        self.m[0] = new_mean;
        self
    }
}

/// An unevaluated sum `hi + lo` of two doubles.
pub(crate) type Pair = (f64, f64);

/// `a + b`, off by a few 2^-106 of the larger term.
#[rustfmt::skip]
pub(crate) fn add(a: Pair, b: Pair) -> Pair {
    let (hi, lo) = two_sum(a.0, b.0);
    two_sum(hi, lo + (a.1 + b.1))
}

/// `a b`, off by a few 2^-106 of itself.
#[rustfmt::skip]
fn mul(a: Pair, b: Pair) -> Pair {
    let hi = a.0 * b.0;
    let lo = a.0.mul_add(b.0, -hi) + (a.0 * b.1 + a.1 * b.0);
    two_sum(hi, lo)
}

/// 2^200, the largest scaled deviation of [`PowerSums`], so that nothing in its
/// `skewness` overflows with up to 2^64 observations.
const DEVIATION_LIMIT: f64 = f64::from_bits((1023 + 200) << 52);

/// The sums of the first three powers of the deviations from the first
/// observation, in twice the working precision, from which the skewness
/// follows without the mean.
///
/// The first observation is at most `sqrt(n - 1)` standard deviations from the
/// mean, so what cancels between the sums stays far below the digits that they
/// have to spare, wherever the data lie. The deviations are multiplied by a
/// power of two, so that no cube overflows or underflows.
#[derive(Clone, Copy, Default)]
#[rustfmt::skip]
struct PowerSums {
    first: f64,
    /// The power of two, or 0 while all observations are equal.
    scale: f64,
    sums: [Pair; 3],
}

#[rustfmt::skip]
impl PowerSums {
    /// Adds the observation number `count`.
    fn push(&mut self, count: u64, x: f64) {
        if count == 1 {
            self.first = x;
        }
        if x == self.first {
            return;
        }
        let mut d = self.deviation(x);
        // Also when `scale` is still 0, where `d` is 0.
        if d.0.abs() > DEVIATION_LIMIT || self.scale == 0.0 {
            self.rescale(x - self.first);
            d = self.deviation(x);
        }
        let square = mul(d, d);
        for (sum, power) in self.sums.iter_mut().zip([d, square, mul(square, d)]) {
            *sum = add(*sum, power);
        }
    }

    /// `x - first`, scaled.
    fn deviation(&self, x: f64) -> Pair {
        two_sum(x * self.scale, -(self.first * self.scale))
    }

    /// Takes the power of two that brings `d` to between 1 and 2 (within
    /// 2^-1000 to 2^1000, which leaves every deviation between 2^-74 and 2^25).
    fn rescale(&mut self, d: f64) {
        let scale = unit_scale(d);
        if self.scale != 0.0 {
            let ratio = scale / self.scale;
            let mut factor = 1.0;
            for sum in &mut self.sums {
                factor *= ratio;
                *sum = mul(*sum, (factor, 0.0));
            }
        }
        self.scale = scale;
    }

    /// With the sums `s1`, `s2`, `s3` the central moments are
    /// `m2 = (n s2 - s1^2) / n^2` and `m3 = (n^2 s3 - 3 n s1 s2 + 2 s1^3) / n^3`,
    /// and the skewness `m3 / m2^(3/2)` needs only the two numerators.
    /// (`skewtest` takes its skewness from here since part 128.)
    fn skewness(&self, count: u64) -> f64 {
        let [s1, s2, s3] = self.sums;
        if count == 2 && s2.0 > 0.0 {
            // Exactly 0, which rounding would hide. Two equal observations have
            // the skewness 0 / 0, as more of them have below.
            return 0.0;
        }
        let n = (count as f64, 0.0);
        let minus = |a: Pair| (-a.0, -a.1);
        let square = mul(s1, s1);
        let n_s2 = mul(n, s2);
        let second = add(n_s2, minus(square));
        let inner = add(mul((3.0, 0.0), n_s2), mul((-2.0, 0.0), square));
        let third = add(mul(mul(n, n), s3), minus(mul(s1, inner)));
        third.0 / (second.0 * second.0.sqrt())
    }
}

/// The power of two that brings `d` to between 1 and 2, within 2^-1000 to 2^1000.
#[rustfmt::skip]
pub(crate) fn unit_scale(d: f64) -> f64 {
    let exponent = (d.to_bits() >> 52) & 0x7ff;
    f64::from_bits((2046 - exponent.clamp(23, 2023)) << 52)
}
