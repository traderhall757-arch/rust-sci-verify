//! Sums of samples about their means, for the correlations, the regression line and
//! the tests that compare means.
//!
//! Formed directly, as `sum (x - mean)^2`, these sums lose digits in three ways. The
//! squares overflow for values above 1e154 and underflow below 1e-154, although the
//! ratios that the statistics need are ordinary numbers. The rounding error of the
//! mean, which grows with the distance of the data from 0, enters every deviation. And
//! differences of such sums (`1 - r^2`, or the difference of two means) keep only
//! what their terms do not cancel.
//!
//! Here every sample is taken relative to its own first value and to a power of two
//! near the largest deviation, both without rounding, and the sums are formed in
//! double-double arithmetic (`scirs2_core::arithmetic::DoubleDouble`; Dekker, Numer.
//! Math. 18 (1971) 224-242; Ogita, Rump and Oishi, SIAM J. Sci. Comput. 26 (2005)
//! 1955-1988). What is computed from them is right to a few units in the last place, at every
//! size of the data and at every distance from 0.

use scirs2_core::arithmetic::DoubleDouble;
use scirs2_core::numeric::NumCast;
use scirs2_core::parallel_ops::{ParallelIterator, par_chunks};

/// `v` as `f64`, exact for `f32` and `f64`.
#[rustfmt::skip]
pub(crate) fn to_f64<F: NumCast>(v: F) -> f64 {
    <f64 as NumCast>::from(v).unwrap_or(f64::NAN)
}

/// `2^exponent` as a product of two powers, which are doubles even where it is not.
#[rustfmt::skip]
fn power_of_two(exponent: i32) -> [f64; 2] {
    let half = exponent / 2;
    [2f64.powi(half), 2f64.powi(exponent - half)]
}

/// `v * 2^exponent`.
#[rustfmt::skip]
pub(crate) fn times_power_of_two(v: f64, exponent: i32) -> f64 {
    let [a, b] = power_of_two(exponent);
    v * a * b
}

/// `a - b` times the power of two `scale`, without rounding (Knuth's two-sum).
/// Quarters of the values are subtracted where the difference of two huge ones could
/// overflow.
#[rustfmt::skip]
#[inline]
fn difference(a: f64, b: f64, scale: [f64; 2]) -> DoubleDouble {
    let huge = a.abs().max(b.abs()) > 1e300;
    let (a, b, back) = if huge {
        (a / 4.0, b / 4.0, 4.0)
    } else {
        (a, b, 1.0)
    };
    let hi = a - b;
    let part = hi - a;
    let lo = (a - (hi - part)) - (b + part);
    let scaled = |v: f64| v * scale[0] * scale[1] * back;
    DoubleDouble {
        hi: scaled(hi),
        lo: scaled(lo),
    }
}

/// `a - b` in units of `2^exponent`.
#[rustfmt::skip]
pub(crate) fn value_difference(a: f64, b: f64, exponent: i32) -> f64 {
    difference(a, b, power_of_two(-exponent)).hi
}

/// A sum of doubles and products that keeps the rounding error of every step (Ogita, Rump
/// and Oishi, algorithms Sum2 and Dot2): as if summed in twice the working precision.
#[rustfmt::skip]
#[derive(Clone, Copy, Default)]
struct Total {
    sum: f64,
    errors: f64,
}

#[rustfmt::skip]
impl Total {
    #[inline]
    fn add(&mut self, v: f64, error: f64) {
        let sum = self.sum + v;
        let part = sum - self.sum;
        self.errors += (self.sum - (sum - part)) + (v - part) + error;
        self.sum = sum;
    }

    /// Adds `a * b`, with the error of the product by Dekker's splitting.
    #[inline]
    fn add_product(&mut self, a: DoubleDouble, b: DoubleDouble) {
        let split = |v: f64| {
            let c = 134_217_729.0 * v; // 2^27 + 1
            let high = c - (c - v);
            (high, v - high)
        };
        let product = a.hi * b.hi;
        let ((a_high, a_low), (b_high, b_low)) = (split(a.hi), split(b.hi));
        let error = ((a_high * b_high - product) + a_high * b_low + a_low * b_high) + a_low * b_low;
        self.add(product, error + (a.hi * b.lo + a.lo * b.hi));
    }

    fn value(self) -> DoubleDouble {
        DoubleDouble::new(self.sum) + DoubleDouble::new(self.errors)
    }
}

/// The power of two next to `largest`, a largest deviation; 0 for 0.
#[rustfmt::skip]
pub(crate) fn exponent(largest: f64) -> i32 {
    if largest == 0.0 {
        0
    } else {
        // The difference of two values can overflow, by less than a factor of 2.
        largest.log2().min(1024.0) as i32
    }
}

/// The power of two next to the largest deviation of a value from the first one of
/// its sample; 0 if every sample is constant.
#[rustfmt::skip]
fn common_exponent(samples: &[&[f64]]) -> i32 {
    let mut largest = 0.0_f64;
    for sample in samples {
        for v in *sample {
            largest = largest.max((v - sample[0]).abs());
        }
    }
    exponent(largest)
}

/// The sum of the deviations and the sum of their squares.
#[rustfmt::skip]
#[inline]
fn sums(deviations: impl Iterator<Item = DoubleDouble>) -> (DoubleDouble, DoubleDouble) {
    let (mut sum, mut squares) = (Total::default(), Total::default());
    for d in deviations {
        sum.add(d.hi, d.lo);
        squares.add_product(d, d);
    }
    (sum.value(), squares.value())
}

/// A sample by its first value and the sums of the deviations `d` from that value
/// and of their squares, with `d` in units of `2^exponent`.
#[rustfmt::skip]
#[derive(Clone, Copy)]
pub(crate) struct Sample {
    /// The number of values
    pub(crate) n: f64,
    /// The first value
    pub(crate) first: f64,
    /// `2^-exponent`
    scale: [f64; 2],
    sum: DoubleDouble,
    squares: DoubleDouble,
}

#[rustfmt::skip]
impl Sample {
    fn new(values: &[f64], scale: [f64; 2]) -> Self {
        let first = values.first().copied().unwrap_or(f64::NAN);
        let (sum, squares) = sums(values.iter().map(|&v| difference(v, first, scale)));
        Sample {
            n: values.len() as f64,
            first,
            scale,
            sum,
            squares,
        }
    }

    /// `n` times the sum of the squared deviations from the mean, in units of
    /// `4^exponent`; exactly 0 for a constant sample.
    fn scaled_squares(&self) -> DoubleDouble {
        self.squares.mul_f64(self.n) - self.sum.square()
    }

    /// The sum of the squared deviations from the mean, in units of `4^exponent`; exactly 0 for
    /// a constant sample.
    pub(crate) fn squares_about_mean(&self) -> f64 {
        self.scaled_squares().hi / self.n
    }

    /// The mean minus `point`, in units of `2^exponent`.
    pub(crate) fn mean_minus(&self, point: f64) -> DoubleDouble {
        let distance = difference(self.first, point, self.scale);
        if distance.hi.is_infinite() {
            return DoubleDouble::new(distance.hi);
        }
        distance + self.sum / DoubleDouble::new(self.n)
    }

    /// The mean minus the mean of `other`, a sample in the same units, in units of
    /// `2^exponent`.
    pub(crate) fn mean_difference(&self, other: &Sample) -> f64 {
        let distance = self.mean_minus(other.first);
        if distance.hi.is_infinite() {
            return distance.hi;
        }
        (distance - other.sum / DoubleDouble::new(other.n)).hi
    }

    /// The mean, for the `exponent` of the units.
    pub(crate) fn mean(&self, exponent: i32) -> f64 {
        self.first + times_power_of_two((self.sum / DoubleDouble::new(self.n)).hi, exponent)
    }

    /// The mean in units of `2^exponent`.
    fn scaled_mean(&self) -> DoubleDouble {
        self.mean_minus(0.0)
    }
}

/// The samples in one unit, `2^exponent`, and that exponent. A value that is
/// not finite makes every sum of its sample NaN.
#[rustfmt::skip]
pub(crate) fn center(samples: &[&[f64]]) -> (Vec<Sample>, i32) {
    in_units(samples, common_exponent(samples))
}

#[rustfmt::skip]
fn in_units(samples: &[&[f64]], exponent: i32) -> (Vec<Sample>, i32) {
    let scale = power_of_two(-exponent);
    let centered = samples.iter().map(|s| Sample::new(s, scale)).collect();
    (centered, exponent)
}

/// As [`center`], with units next to the largest distance from the first value of the first
/// sample, so that the squares of the differences between the means are ordinary numbers too.
#[rustfmt::skip]
pub(crate) fn center_groups(samples: &[&[f64]]) -> (Vec<Sample>, i32) {
    let origin = samples[0][0];
    let largest = samples
        .iter()
        .flat_map(|s| s.iter())
        .fold(0.0_f64, |m, v| m.max((v - origin).abs()));
    in_units(samples, exponent(largest))
}

/// The differences `a[i] - b[i]` of pairs, which are not rounded: their mean and the sum of their
/// squared deviations from it, in units of `2^exponent` and `4^exponent`, and that exponent.
#[rustfmt::skip]
pub(crate) fn paired_differences(a: &[f64], b: &[f64]) -> (f64, f64, i32) {
    // Quarters where a difference could overflow.
    let huge = a.iter().chain(b).any(|v| v.abs() > 1e300);
    let units = [if huge { 0.25 } else { 1.0 }, 1.0];
    let differences: Vec<DoubleDouble> = a
        .iter()
        .zip(b)
        .map(|(&a, &b)| difference(a, b, units))
        .collect();
    let first = differences[0];
    let largest = differences
        .iter()
        .fold(0.0_f64, |m, &d| m.max((d - first).hi.abs()));
    let exponent = exponent(largest);
    let [s, t] = power_of_two(-exponent);
    let scaled = |d: DoubleDouble| DoubleDouble {
        hi: d.hi * s * t,
        lo: d.lo * s * t,
    };
    let n = differences.len() as f64;
    let (sum, squares) = sums(differences.iter().map(|&d| scaled(d - first)));
    let start = scaled(first);
    let mean = if start.hi.is_infinite() {
        start.hi
    } else {
        (start + sum / DoubleDouble::new(n)).hi
    };
    let squares = (squares.mul_f64(n) - sum.square()).hi / n;
    (mean, squares, exponent + if huge { 2 } else { 0 })
}

/// The deviations of the values from their mean, and the size of the values, both in units of a
/// power of two next to the largest difference from the first value.
#[rustfmt::skip]
pub(crate) fn deviations(values: &[f64]) -> (Vec<f64>, f64) {
    let (samples, _) = center(&[values]);
    let sample = &samples[0];
    let mean = sample.sum / DoubleDouble::new(sample.n);
    let rest = values
        .iter()
        .map(|&v| (difference(v, sample.first, sample.scale) - mean).hi)
        .collect();
    let largest = values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    (rest, difference(largest, 0.0, sample.scale).hi)
}

/// The regression line of pairs `(x, y)`, with their correlation.
#[rustfmt::skip]
pub(crate) struct Line {
    /// The slope
    pub(crate) slope: f64,
    /// The value at `x = 0`
    pub(crate) intercept: f64,
    /// Pearson's correlation coefficient; NaN if all `y` are equal
    pub(crate) r: f64,
    /// `sqrt(r^2 / (1 - r^2))` with the sign of `r`, which is `t / sqrt(df)` of the test for no
    /// correlation; infinite if the points lie on a line
    pub(crate) ratio: f64,
    /// The standard error of the slope for one degree of freedom, in units of `2^units`
    error: f64,
    units: i32,
}

#[rustfmt::skip]
impl Line {
    /// The standard error of the slope, for `df` degrees of freedom of the residuals.
    pub(crate) fn slope_error(&self, df: f64) -> f64 {
        times_power_of_two(self.error / df.sqrt(), self.units)
    }
}

/// The regression line, or `None` if all `x` are equal.
#[rustfmt::skip]
pub(crate) fn line(x: &[f64], y: &[f64]) -> Option<Line> {
    let ((sx, x_exponent), (sy, y_exponent)) = (center(&[x]), center(&[y]));
    let (sx, sy) = (sx[0], sy[0]);
    let mut products = Total::default();
    for (&a, &b) in x.iter().zip(y) {
        let (dx, dy) = (
            difference(a, sx.first, sx.scale),
            difference(b, sy.first, sy.scale),
        );
        products.add_product(dx, dy);
    }
    // n times the sums of squares and products about the means.
    let (xx, yy) = (sx.scaled_squares(), sy.scaled_squares());
    let xy = products.value().mul_f64(sx.n) - sx.sum * sy.sum;
    if xx.hi == 0.0 {
        return None;
    }
    let slope = xy / xx;
    // xx yy (1 - r^2), which is xx times (n times) the sum of the squared residuals.
    let mut rest = xx * yy - xy.square();
    if rest.hi <= 1e-14 * xx.hi * yy.hi {
        // Next to a line even these sums cancel: the residuals one by one.
        let (mut sum, mut squares) = (Total::default(), Total::default());
        for (&a, &b) in x.iter().zip(y) {
            let residual =
                difference(b, sy.first, sy.scale) - slope * difference(a, sx.first, sx.scale);
            sum.add(residual.hi, residual.lo);
            squares.add_product(residual, residual);
        }
        rest = (squares.value().mul_f64(sx.n) - sum.value().square()) * xx;
        if rest.hi <= 1e-58 * xx.hi * yy.hi {
            // The rounding of the slope: the points lie on the line.
            rest = DoubleDouble::ZERO;
        }
    }
    let units = y_exponent - x_exponent;
    let (height, rise) = (sy.scaled_mean(), slope * sx.scaled_mean());
    let mut intercept = height - rise;
    if intercept.hi.abs() <= 1e-29 * height.hi.abs() {
        // The rounding of the slope: the line goes through the origin.
        intercept = DoubleDouble::ZERO;
    }
    let r = xy.hi / (xx * yy).hi.sqrt();
    Some(Line {
        slope: times_power_of_two(slope.hi, units),
        intercept: times_power_of_two(intercept.hi, y_exponent),
        r: if r.is_nan() { r } else { r.clamp(-1.0, 1.0) },
        ratio: xy.hi / rest.hi.sqrt(),
        error: rest.hi.sqrt() / xx.hi,
        units,
    })
}

/// The sums of the second, third and fourth powers of the deviations from the mean, in units of the same
/// power of a power of two; exactly 0 for a constant sample. Samples of more than 10,000 values are
/// added up in `workers` parts at once.
#[rustfmt::skip]
pub(crate) fn central_power_sums(values: &[f64], workers: usize) -> [f64; 3] {
    let (samples, _) = center(&[values]);
    let sample = &samples[0];
    let mean = sample.sum / DoubleDouble::new(sample.n);
    let part = |values: &[f64]| {
        let mut totals = [Total::default(); 3];
        for &v in values {
            let deviation = (difference(v, sample.first, sample.scale) - mean).hi;
            let mut power = deviation;
            for total in &mut totals {
                power *= deviation;
                total.add(power, 0.0);
            }
        }
        totals.map(|t| t.value().hi)
    };
    if values.len() <= 10_000 || workers <= 1 {
        return part(values);
    }
    let parts: Vec<[f64; 3]> = par_chunks(values, values.len().div_ceil(workers))
        .map(part)
        .collect();
    [0, 1, 2].map(|k| compensated_sum(parts.iter().map(|p| p[k])))
}

/// The sum of the values as if formed in twice the working precision.
#[rustfmt::skip]
pub(crate) fn compensated_sum(values: impl Iterator<Item = f64>) -> f64 {
    let mut total = Total::default();
    for v in values {
        total.add(v, 0.0);
    }
    total.value().hi
}

/// Replaces the values by their distances from the mean in units of the standard deviation, whose
/// divisor is `n - ddof`; `false`, and no change, for a constant sample.
#[rustfmt::skip]
pub(crate) fn standardize(values: &mut [f64], ddof: usize) -> bool {
    let (samples, _) = center(&[&*values]);
    let sample = &samples[0];
    let squares = sample.squares_about_mean();
    if squares == 0.0 {
        return false;
    }
    let deviation = (squares / (sample.n - ddof as f64)).sqrt();
    let mean = sample.sum / DoubleDouble::new(sample.n);
    for v in values {
        *v = (difference(*v, sample.first, sample.scale) - mean).hi / deviation;
    }
    true
}
