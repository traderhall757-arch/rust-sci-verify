//! Sums of samples about their means, for the t-tests and the correlations.
//!
//! Formed directly, as `sum (x - mean)^2`, these sums lose digits in three ways. The squares
//! overflow for values above 1e154 and underflow below 1e-154, although the ratios that the
//! statistics need are ordinary numbers. The rounding error of the mean, which grows with the
//! distance of the data from 0, enters every deviation. And differences of such sums
//! (`1 - r^2`, or the difference of two means) keep only what their terms do not cancel.
//!
//! Here every value is taken relative to the first value of its sample and in units of a power
//! of two next to the largest such difference, both without rounding, and the sums are formed in
//! twice the working precision (Dekker, Numer. Math. 18 (1971) 224-242). What is computed from
//! them is right to a few units in the last place, at every size of the data and at every
//! distance from 0.

use std::ops::{Add, Div, Mul, Sub};

/// A number in twice the working precision: the unevaluated sum of a double and the rest that
/// rounding to it left out.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Twofold {
    /// The number, rounded.
    pub(crate) hi: f64,
    lo: f64,
}

impl Twofold {
    const ZERO: Self = Twofold { hi: 0.0, lo: 0.0 };

    /// `a + b` without rounding (Knuth's two-sum). An infinite sum has no rest.
    fn sum(a: f64, b: f64) -> Self {
        let hi = a + b;
        if hi.is_infinite() {
            return hi.into();
        }
        let part = hi - a;
        let lo = (a - (hi - part)) + (b - part);
        Twofold { hi, lo }
    }

    /// `a * b` without rounding, by Dekker's splitting of the factors.
    fn product(a: f64, b: f64) -> Self {
        let split = |v: f64| {
            let c = 134_217_729.0 * v; // 2^27 + 1
            let high = c - (c - v);
            (high, v - high)
        };
        let hi = a * b;
        let ((a_high, a_low), (b_high, b_low)) = (split(a), split(b));
        let lo = ((a_high * b_high - hi) + a_high * b_low + a_low * b_high) + a_low * b_low;
        Twofold { hi, lo }
    }

    /// The number times a power of two, which is exact.
    fn scaled(self, power: f64) -> Self {
        Twofold {
            hi: self.hi * power,
            lo: self.lo * power,
        }
    }
}

impl From<f64> for Twofold {
    fn from(v: f64) -> Self {
        Twofold { hi: v, lo: 0.0 }
    }
}

impl Add for Twofold {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let high = Twofold::sum(self.hi, other.hi);
        Twofold::sum(high.hi, high.lo + (self.lo + other.lo))
    }
}

impl Sub for Twofold {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + Twofold {
            hi: -other.hi,
            lo: -other.lo,
        }
    }
}

impl Mul for Twofold {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let p = Twofold::product(self.hi, other.hi);
        Twofold::sum(p.hi, p.lo + (self.hi * other.lo + self.lo * other.hi))
    }
}

impl Div for Twofold {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        let quotient = self.hi / other.hi;
        let rest = self - other * quotient.into();
        Twofold::sum(quotient, rest.hi / other.hi)
    }
}

/// 1/4 where the difference of two of the values could overflow, or else 1: a factor to take the
/// values times.
pub(crate) fn headroom(samples: &[&[f64]]) -> f64 {
    let huge = samples.iter().any(|s| s.iter().any(|v| v.abs() > 1e300));
    if huge {
        0.25
    } else {
        1.0
    }
}

/// The values of a sample, times `factor`.
pub(crate) fn exact(values: &[f64], factor: f64) -> Vec<Twofold> {
    values.iter().map(|v| (v * factor).into()).collect()
}

/// The differences `a[i] - b[i]` of a sample of pairs without rounding, times `factor`.
pub(crate) fn exact_differences(a: &[f64], b: &[f64], factor: f64) -> Vec<Twofold> {
    let pairs = a.iter().zip(b);
    pairs
        .map(|(a, b)| Twofold::sum(a * factor, -b * factor))
        .collect()
}

/// A sample by the sums of its deviations from its first value and of their squares, in units of
/// `unit` and its square.
pub(crate) struct Sample {
    /// The number of values.
    pub(crate) n: f64,
    /// A power of two.
    pub(crate) unit: f64,
    first: Twofold,
    sum: Twofold,
    squares: Twofold,
}

impl Sample {
    fn new(values: &[Twofold], unit: f64) -> Self {
        let mut sample = Sample {
            n: values.len() as f64,
            unit,
            first: values[0],
            sum: Twofold::ZERO,
            squares: Twofold::ZERO,
        };
        for &v in values {
            let d = sample.deviation(v);
            sample.sum = sample.sum + d;
            sample.squares = sample.squares + d * d;
        }
        sample
    }

    /// `v` minus the first value.
    fn deviation(&self, v: Twofold) -> Twofold {
        (v - self.first).scaled(1.0 / self.unit)
    }

    /// The sum of the squared deviations from the mean; exactly 0 for a constant sample.
    fn squares_about_mean(&self) -> Twofold {
        self.squares - self.sum * self.sum / self.n.into()
    }

    /// The variance, with the divisor `n - 1`, in units of `unit^2`.
    pub(crate) fn variance(&self) -> f64 {
        self.squares_about_mean().hi / (self.n - 1.0)
    }

    /// The mean.
    pub(crate) fn mean(&self) -> f64 {
        (self.first + (self.sum / self.n.into()).scaled(self.unit)).hi
    }

    /// The mean minus `point`, in units of `unit`.
    pub(crate) fn mean_minus(&self, point: f64) -> Twofold {
        (self.first - point.into()).scaled(1.0 / self.unit) + self.sum / self.n.into()
    }

    /// The mean minus that of `other`, a sample in the same units, minus `point`.
    pub(crate) fn mean_difference(&self, other: &Sample, point: f64) -> Twofold {
        self.mean_minus(point) - other.mean_minus(0.0)
    }
}

/// The samples, each of at least one value, in units that all of them share: a power of
/// two next to the largest distance of a value from the first one of its sample, and between
/// 2^-1000 and 2^1000, so that its inverse is a double too.
pub(crate) fn center(samples: &[Vec<Twofold>]) -> Vec<Sample> {
    let distances = samples
        .iter()
        .flat_map(|sample| sample.iter().map(|&v| (v - sample[0]).hi.abs()));
    let largest = distances.fold(0.0, f64::max);
    let unit = if largest == 0.0 || largest.is_infinite() {
        1.0
    } else {
        2f64.powi(largest.log2().clamp(-1000.0, 1000.0) as i32)
    };
    samples.iter().map(|s| Sample::new(s, unit)).collect()
}

/// Pearson's correlation coefficient `r` of pairs `(x, y)` of finite values, and
/// `r / sqrt(1 - r^2)`, which is `t / sqrt(n - 2)` of the test for no correlation: infinite if the
/// points lie on a line. `None` if the `x` or the `y` are all equal.
///
/// `1 - r^2` is the share of the squares of `y` that the regression line leaves over. It is taken
/// from the residuals, because next to a line the rounded `r` does not determine it.
pub(crate) fn correlation(x: &[f64], y: &[f64]) -> Option<(f64, f64)> {
    let [xs, ys] = [x, y].map(|v| exact(v, headroom(&[v])));
    let [sx, sy] = [&xs, &ys].map(|v| center(std::slice::from_ref(v)).remove(0));
    let n = sx.n.into();
    let deviations = || {
        let pairs = xs.iter().zip(&ys);
        pairs.map(|(&a, &b)| (sx.deviation(a), sy.deviation(b)))
    };
    let products = deviations().fold(Twofold::ZERO, |sum, (a, b)| sum + a * b);
    let (xx, yy) = (sx.squares_about_mean(), sy.squares_about_mean());
    let xy = products - sx.sum * sy.sum / n;
    if xx.hi == 0.0 || yy.hi == 0.0 {
        return None;
    }
    let slope = xy / xx;
    let residuals: Vec<Twofold> = deviations().map(|(a, b)| b - slope * a).collect();
    let (sum, squares) = residuals
        .iter()
        .fold((Twofold::ZERO, Twofold::ZERO), |(sum, squares), &r| {
            (sum + r, squares + r * r)
        });
    let rest = (squares - sum * sum / n).hi;
    // The residuals of points on a line are the rounding errors of the slope, about 1e-32.
    let rest = if rest <= 1e-58 * yy.hi { 0.0 } else { rest };
    let r = xy.hi / (xx.hi * yy.hi).sqrt();
    Some((r.clamp(-1.0, 1.0), xy.hi / (xx.hi * rest).sqrt()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn twofold_arithmetic_keeps_the_rest() {
        let a = Twofold::sum(1e16, 1.5);
        assert_eq!((a.hi, a.lo), (1e16 + 2.0, -0.5));
        // (2^27 + 1)^2 = 2^54 + 2^28 + 1
        let v = 134_217_729.0;
        let square = Twofold::product(v, v);
        assert_eq!((square.hi, square.lo), (18_014_398_777_917_440.0, 1.0));
        let root = square / v.into();
        assert_eq!((root.hi, root.lo), (v, 0.0));
        let third = Twofold::from(1.0) / 3.0.into();
        let rest = third * 3.0.into() - 1.0.into();
        assert!(rest.hi.abs() < 1e-31);
        assert_eq!(Twofold::sum(f64::MAX, f64::MAX).hi, f64::INFINITY);
    }

    #[test]
    fn samples_keep_their_digits_at_every_size_and_offset() {
        // Mean 2.5 and variance 5/3.
        let values = [1.0, 2.0, 4.0, 3.0];
        for (size, offset) in [
            (1.0, 0.0),
            (1.0, 1e15),
            (f64::MIN_POSITIVE * 2f64.powi(-38), 0.0),
            (2f64.powi(1020), 0.0),
        ] {
            let data = values.map(|v| v * size + offset);
            let factor = headroom(&[&data]);
            let sample = center(&[exact(&data, factor)]).remove(0);
            let unit = sample.unit / factor / size;
            assert_eq!(sample.variance() * unit * unit, 5.0 / 3.0);
            assert_eq!(sample.mean() / factor, 2.5 * size + offset);
            let distance = sample.mean_minus((size + offset) * factor).hi;
            assert_eq!(distance * unit, 1.5);
        }
    }

    #[test]
    fn a_constant_sample_has_no_variance() {
        let sample = center(&[exact(&[0.1; 7], 1.0)]).remove(0);
        assert_eq!((sample.variance(), sample.mean()), (0.0, 0.1));
        assert!(correlation(&[0.1; 3], &[1.0, 2.0, 4.0]).is_none());
        assert!(correlation(&[1.0, 2.0, 4.0], &[0.1; 3]).is_none());
    }

    #[test]
    fn correlation_next_to_a_line() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let line = x.map(|v| 7.0 - 0.1 * v);
        assert_eq!(correlation(&x, &x), Some((1.0, f64::INFINITY)));
        assert_eq!(
            correlation(&x, &x.map(|v| -v)),
            Some((-1.0, f64::NEG_INFINITY))
        );
        // 0.1 v is rounded, so these points are not quite on a line.
        let ratio = correlation(&x, &line).unwrap().1;
        assert!(ratio < -1e14 && ratio.is_finite());
        // mpmath: t = 9298876968.630447 with y[4] = 5 + 2^-30
        let near = [1.0, 2.0, 3.0, 4.0, 5.0 + 2f64.powi(-30)];
        let t = correlation(&x, &near).unwrap().1 * 3f64.sqrt();
        assert!((t / 9_298_876_968.630_447 - 1.0).abs() < 1e-14, "{t}");
    }
}
