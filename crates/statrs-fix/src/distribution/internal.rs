//! The bisection over whole numbers behind the default `inverse_cdf`, and the
//! Stirling remainder, deviance and two-sum behind the binomial pmf and the densities.

use crate::function::gamma;
use num_traits::{Float, Num};

/// The smallest `k` in `(lb, ub]` with `reached(k)` (fix 0005); `ub` when
/// no smaller count is reached. The midpoint never leaves the range of `K`.
#[rustfmt::skip]
pub(crate) fn integral_search<K: Num + Ord + Clone>(
    reached: impl Fn(&K) -> bool,
    lb: K,
    ub: K,
) -> K {
    let two = K::one() + K::one();
    let mut lb = lb;
    let mut ub = ub;
    while lb.clone() + K::one() < ub {
        let mid = lb.clone() / two.clone()
            + ub.clone() / two.clone()
            + (lb.clone() % two.clone() + ub.clone() % two.clone()) / two.clone();
        if reached(&mid) {
            ub = mid;
        } else {
            lb = mid;
        }
    }
    ub
}

/// The smallest `k` in `min..=max` with `reached(k)` (fix 0005), or `max`:
/// doubling from 2 (capped at `max`) brackets it for [`integral_search`].
#[rustfmt::skip]
pub(crate) fn integral_quantile<K: Num + Ord + Clone>(
    reached: impl Fn(&K) -> bool,
    min: K,
    max: K,
) -> K {
    if reached(&min) {
        return min;
    }
    let two = K::one() + K::one();
    let mut lb = min.clone();
    let mut ub = two.clone().clamp(min, max.clone());
    while ub < max && !reached(&ub) {
        lb = ub.clone();
        ub = if ub > max.clone() / two.clone() {
            max.clone()
        } else {
            ub * two.clone()
        };
    }
    integral_search(reached, lb, ub)
}

/// delta(k) = ln(k!) - ln(sqrt(2 pi k) (k / e)^k) for k = 1 to 15, from
/// mpmath at 60 digits (Loader 2000).
#[rustfmt::skip]
const STIRLING_REMAINDER: [f64; 15] = [
    0.08106146679532726,
    0.0413406959554093,
    0.02767792568499834,
    0.020790672103765093,
    0.016644691189821193,
    0.013876128823070748,
    0.01189670994589177,
    0.010411265261972096,
    0.009255462182712733,
    0.00833056343336287,
    0.007573675487951841,
    0.00694284010720953,
    0.006408994188004207,
    0.0059513701127588475,
    0.005554733551962801,
];

/// The remainder delta(k) of Stirling's formula for a whole k >= 1: the table,
/// then the asymptotic series DLMF 5.11.1 (six terms).
#[rustfmt::skip]
pub(crate) fn stirling_remainder(k: f64) -> f64 {
    if k <= 15.0 {
        return STIRLING_REMAINDER[k as usize - 1];
    }
    let u = 1.0 / (k * k);
    (1.0 / 12.0
        - u * (1.0 / 360.0
            - u * (1.0 / 1260.0
                - u * (1.0 / 1680.0 - u * (1.0 / 1188.0 - u * (691.0 / 360360.0))))))
        / k
}
/// a + b as the rounded sum and its exact error (Knuth, TAOCP vol. 2, 4.2.2
/// Theorem B).
#[rustfmt::skip]
pub(crate) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let b_part = s - a;
    (s, (a - (s - b_part)) + (b - b_part))
}
/// The deviance D(x, m) = x ln(x / m) + m - x as a pair of doubles, for m and
/// d = m - x given as pairs: the series in v = d / (m + x) (DLMF 4.6.4) for
/// |v| < 1/2, otherwise x ln(x / m) + d (Loader 2000).
#[rustfmt::skip]
pub(crate) fn deviance(x: f64, m: (f64, f64), d: (f64, f64)) -> (f64, f64) {
    let (s, s_err) = two_sum(m.0, x);
    let (s, s_lo) = two_sum(s, s_err + m.1);
    let v = d.0 / s;
    if v.abs() < 0.5 {
        // d / (m + x) = v + v_lo.
        let v_lo = ((-v).mul_add(s, d.0) + d.1 - v * s_lo) / s;
        let dv = d.0 * v;
        let dv_lo = d.0.mul_add(v, -dv) + d.0 * v_lo + d.1 * v;
        let v2 = v * v;
        let mut term = 2.0 * x * v;
        let mut sum = 0.0;
        let mut j = 3.0;
        loop {
            term *= v2;
            let next = sum + term / j;
            if next == sum {
                break;
            }
            sum = next;
            j += 2.0;
        }
        let (hi, lo) = two_sum(dv, -sum);
        return (hi, lo + dv_lo);
    }
    let ratio = x / m.0;
    let (ln_ratio, ratio_lo) = if ratio.is_finite() {
        // x / m = ratio (1 + ratio_lo).
        (
            ratio.ln(),
            ((-ratio).mul_add(m.0, x) - ratio * m.1) / (ratio * m.0),
        )
    } else {
        (x.ln() - m.0.ln(), 0.0)
    };
    let prod = x * ln_ratio;
    let prod_lo = x.mul_add(ln_ratio, -prod) + x * ratio_lo;
    let (hi, lo) = two_sum(prod, d.0);
    (hi, lo + prod_lo + d.1)
}

// Part 122 of the project (patch 0003); at the end of the file, so that the line numbers in
// `.cargo/mutants.toml` stay.

/// `hi + lo` as the rounded sum and its error, or an infinite `hi` alone.
#[rustfmt::skip]
pub(crate) fn normalize(hi: f64, lo: f64) -> (f64, f64) {
    if hi.is_infinite() {
        (hi, 0.0)
    } else {
        two_sum(hi, lo)
    }
}

/// The deviance term of [`deviance`] for a real `x > 0`, given like `m` as an
/// unevaluated sum (a shape less 1, which is no `f64` above 2^53). The low
/// part moves the term by `x.1 ln(x / m)`, its derivative in `x`; the next
/// order is below `1 / x`. The term scales with `x` and `m`, so next to the
/// largest double it is formed from 2^-64 times both.
#[rustfmt::skip]
pub(crate) fn real_deviance(x: (f64, f64), m: (f64, f64)) -> (f64, f64) {
    let scale = if x.0.max(m.0) > 1e300 {
        1.0 / 18446744073709551616.0
    } else {
        1.0
    };
    let (x0, m) = (x.0 * scale, (m.0 * scale, m.1 * scale));
    let (d, d_err) = two_sum(m.0, -x0);
    let (hi, mut lo) = deviance(x0, m, two_sum(d, d_err + m.1));
    if x.1 != 0.0 {
        lo += x.1 * (x0 / m.0).min(f64::MAX).ln();
    }
    // Where the term was scaled, `lo` is below the last digit of `hi`.
    normalize(hi / scale, lo)
}

/// The deviance term of `x` from the product `m = r y` (see
/// [`real_deviance`]), with `m`, whose rounding error is kept. Where `m`
/// underflows, its logarithm comes from those of `r` and `y`.
#[rustfmt::skip]
pub(crate) fn product_deviance(x: (f64, f64), r: (f64, f64), y: f64) -> ((f64, f64), (f64, f64)) {
    let m = r.0 * y;
    let m = (m, r.0.mul_add(y, -m) + r.1 * y);
    let term = if m.0 < f64::MIN_POSITIVE {
        (x.0 * (x.0.ln() - r.0.ln() - y.ln() - 1.0), 0.0)
    } else {
        real_deviance(x, m)
    };
    (term, m)
}

/// A density in the form `c exp(-e)`, kept apart because either part alone can
/// underflow or overflow where the density does not.
#[rustfmt::skip]
pub(crate) struct SplitDensity {
    /// The factor `c`, unless that is no normal `f64`.
    pub(crate) factor: f64,
    /// `ln c`.
    pub(crate) ln_factor: f64,
    /// The exponent `e` as an unevaluated sum of two doubles, so that
    /// `exp(-e)` keeps its last digits near `e = 745`.
    pub(crate) exponent: (f64, f64),
}

#[rustfmt::skip]
impl SplitDensity {
    /// The density. A factor that is no normal number joins the exponent;
    /// where `exp(-e)` alone would underflow or overflow, its fourth root
    /// (`e / 4` is exact) is multiplied in one at a time.
    pub(crate) fn value(&self) -> f64 {
        let (factor, e) = if self.factor.is_normal() {
            (self.factor, self.exponent)
        } else {
            let (hi, lo) = self.exponent;
            (1.0, normalize(hi - self.ln_factor, lo))
        };
        let factor = factor * (1.0 - e.1);
        if e.0 > 1500.0 {
            // exp(-1500) is below 1e-651.
            0.0
        } else if e.0.abs() > 700.0 {
            let root = (-0.25 * e.0).exp();
            factor * root * root * root * root
        } else {
            factor * (-e.0).exp()
        }
    }

    /// The logarithm of the density.
    pub(crate) fn ln(&self) -> f64 {
        self.ln_factor - self.exponent.0
    }
}

/// 2^200, which lifts numbers below 1e-270 to where the rounding errors of their
/// sums and products are numbers too.
#[rustfmt::skip]
pub(crate) const BOOST: f64 = 1.6069380442589903e60;

/// `(x - location) / scale` as an unevaluated sum `hi + lo`, so that a function
/// with a large condition number in it, like `exp`, keeps its last digits. The
/// low part holds the rounding errors of the subtraction (Knuth's two-sum) and
/// of the division (its exact remainder); it is 0 where `hi` is infinite, NaN or
/// too large to matter. Where `x - location` overflows, half of it does not.
/// For a tiny scale the remainder is formed from [`BOOST`] times both numbers, as
/// it would underflow.
#[rustfmt::skip]
pub(crate) fn standardize(x: f64, location: f64, scale: f64) -> (f64, f64) {
    let unit = if (x - location).is_finite() { 1.0 } else { 0.5 };
    let (d, d_err) = two_sum(unit * x, -unit * location);
    let z = d / scale;
    let boost = if scale < 1e-270 { BOOST } else { 1.0 };
    let scale = boost * scale;
    let rest = ((-z).mul_add(scale, boost * d) + boost * d_err) / scale;
    if z.abs() < 1e10 && rest.is_finite() {
        (z / unit, rest / unit)
    } else {
        (z / unit, 0.0)
    }
}

/// `(x / y)^power` for `x, y >= 0` and `power > 0` as an unevaluated sum
/// `hi + lo`, where `lo` is what the rounding error of `x / y` makes of the
/// result (its exact remainder times `power`). Where the quotient leaves the
/// range of the normal numbers although its power need not, the power is built
/// from the fourth roots of `x` and `y`, whose quotient does not. The remainder of
/// two tiny numbers is that of [`BOOST`] times both.
#[rustfmt::skip]
pub(crate) fn quotient_power(x: f64, y: f64, power: f64) -> (f64, f64) {
    let q = x / y;
    if !q.is_normal() {
        let root = (x.sqrt().sqrt() / y.sqrt().sqrt()).powf(power);
        return ((root * root) * (root * root), 0.0);
    }
    let value = q.powf(power);
    let boost = if x.min(y) < 1e-270 { BOOST } else { 1.0 };
    let (x, y) = (boost * x, boost * y);
    let rest = value * (power * ((-q).mul_add(y, x) / x));
    (value, if rest.is_finite() { rest } else { 0.0 })
}

/// `scale * (base + base_lo)^(1 / power)` for `base >= 0`. Where the root is no
/// normal number, its square root is multiplied in twice, so that nothing
/// overflows or underflows where the result does not. The rounding error of
/// `1 / power`, which a large logarithm of the base would magnify, is put back
/// with that of the base.
#[rustfmt::skip]
pub(crate) fn scaled_root(scale: f64, (base, base_lo): (f64, f64), power: f64) -> f64 {
    let inverse = 1.0 / power;
    let root = base.powf(inverse);
    let value = if root.is_normal() {
        scale * root
    } else {
        let root = base.powf(0.5 * inverse);
        scale * root * root
    };
    let rest = inverse * ((-inverse).mul_add(power, 1.0) * base.ln() + base_lo / base);
    if rest.is_finite() {
        value * (1.0 + rest)
    } else {
        value
    }
}

/// The smallest `x` in `[min, max]` with `reached(x)`, for a condition that
/// holds from some `x` on (`F(x) >= p`): the quantile of a distribution of which
/// only that is known. An end of the support that is not finite is replaced by a
/// bracket that doubles outward from 2 or -2. The bracket is then halved until no
/// number lies between its ends: in the logarithm while they are more than a
/// factor of 4 apart, so that a quantile near 0 is found as fast as any other
/// and to the same relative accuracy, and at 0 first if that lies inside. At most
/// about 70 steps for `f64` after the bracket. Returns `max` where nothing is
/// reached.
#[rustfmt::skip]
pub(crate) fn real_quantile<K: Float>(reached: impl Fn(K) -> bool, min: K, max: K) -> K {
    let zero = K::zero();
    let two = K::one() + K::one();
    let mut low = min;
    if min.is_finite() {
        if reached(min) {
            return min;
        }
    } else {
        low = -two;
        while reached(low) {
            if low.is_infinite() {
                return low;
            }
            low = low + low;
        }
    }
    let mut high = max;
    if !max.is_finite() {
        high = two;
        while !reached(high) {
            if high.is_infinite() {
                return max;
            }
            low = low.max(high);
            high = high + high;
        }
    }
    // Doubling past the largest number: the quantile may still be below it.
    if low.is_infinite() {
        low = K::min_value();
        if reached(low) {
            return low;
        }
    }
    if high.is_infinite() {
        high = K::max_value();
        if !reached(high) {
            return max;
        }
    }
    if low < zero && high > zero {
        if reached(zero) {
            high = zero;
        } else {
            low = zero;
        }
    }
    loop {
        let mid = middle(low, high);
        if !(mid > low && mid < high) {
            return high;
        }
        if reached(mid) {
            high = mid;
        } else {
            low = mid;
        }
    }
}

/// A point between `low` and `high`, which do not lie on two sides of 0: their
/// geometric mean where they are more than a factor of 4 apart (from the smallest
/// positive number where one of them is 0), else their mean.
#[rustfmt::skip]
fn middle<K: Float>(low: K, high: K) -> K {
    let two = K::one() + K::one();
    let (near, far) = (low.abs().min(high.abs()), low.abs().max(high.abs()));
    if far / two / two > near {
        let smallest = K::min_positive_value() * K::epsilon();
        let mean = near.max(smallest).sqrt() * far.sqrt();
        if high > K::zero() { mean } else { -mean }
    } else {
        low + (high - low) / two
    }
}

#[rustfmt::skip]
impl SplitDensity {
    /// `c / x exp(-e)` for `c, x > 0`, where `c / x` may leave the range of `f64`.
    pub(crate) fn new(c: f64, x: f64, exponent: (f64, f64)) -> Self {
        let factor = c / x;
        SplitDensity {
            factor,
            ln_factor: if factor.is_normal() {
                factor.ln()
            } else {
                c.ln() - x.ln()
            },
            exponent,
        }
    }

    /// The logarithm of the density, taken of the density itself where that is a
    /// normal number, which saves a rounding.
    pub(crate) fn ln_of_value(&self) -> f64 {
        let value = self.value();
        if value.is_normal() {
            value.ln()
        } else {
            self.ln()
        }
    }
}

/// `a b` as the rounded product and its error.
#[rustfmt::skip]
pub(crate) fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p))
}

/// The product of two unevaluated sums, as one.
#[rustfmt::skip]
pub(crate) fn sum_product(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (hi, lo) = two_product(a.0, b.0);
    (hi, lo + (a.0 * b.1 + a.1 * b.0))
}

/// The quotient of two unevaluated sums, as one.
#[rustfmt::skip]
pub(crate) fn sum_quotient(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let q = a.0 / b.0;
    (q, ((-q).mul_add(b.0, a.0) + a.1 - q * b.1) / b.0)
}

/// `x / y` for `x, y > 0` as an unevaluated sum `hi + lo`, where `lo` is what the
/// exact remainder of the division adds. The remainder of two tiny numbers is that
/// of [`BOOST`] times both; `lo` is 0 where it leaves the range of `f64`.
#[rustfmt::skip]
pub(crate) fn quotient(x: f64, y: f64) -> (f64, f64) {
    let q = x / y;
    let boost = if x.min(y) < 1e-270 { BOOST } else { 1.0 };
    let rest = (-q).mul_add(boost * y, boost * x) / (boost * y);
    (q, if rest.is_finite() { rest } else { 0.0 })
}

/// `n t^a e^-t / (Gamma(a) x)` for finite `a, n, x > 0` and `t > 0`, given as an
/// unevaluated sum, with `ln t` in `ln_t`: the density of a power of a gamma
/// variable.
///
/// The sum `a ln t - t - ln Gamma(a)` rounds terms far larger than itself, and the
/// product of powers overflows. The value is
/// `n R(a) exp(-D(a, t)) / x`, with `R(a) = a^a e^-a / Gamma(a)`
/// (`gamma::rgamma_scaled`) and the deviance `D(a, t) = a ln(a / t) + t - a` of
/// Loader (see [`deviance`]), where nothing large cancels. `ln_t` counts only
/// where `t` is no normal number.
#[rustfmt::skip]
pub(crate) fn gamma_power_split(
    a: f64,
    t: (f64, f64),
    ln_t: f64,
    (n, x): (f64, f64),
) -> SplitDensity {
    if t.0 == f64::INFINITY {
        return SplitDensity {
            factor: 1.0,
            ln_factor: 0.0,
            exponent: t,
        };
    }
    let (c, exponent) = if !t.0.is_normal() {
        (gamma::rgamma_scaled(a), (a * (a.ln() - ln_t - 1.0), 0.0))
    } else if a == 1.0 {
        (t.0, t)
    } else {
        (gamma::rgamma_scaled(a), real_deviance((a, 0.0), t))
    };
    SplitDensity::new(n * c, x, exponent)
}

// Part 13 of the patch. It stands at the end so that the line numbers in `.cargo/mutants.toml` stay.

use super::{DiscreteCDF, InverseCdfError};
use core::f64::consts as f64_consts;

/// A count as an unevaluated sum `hi + lo`, exact beyond 2^53 too.
#[rustfmt::skip]
pub(crate) fn split_count(k: u64) -> (f64, f64) {
    let hi = k as f64;
    (hi, (i128::from(k) - hi as i128) as f64)
}

/// The deviance of a count `x`, 0 included, from its mean `m > 0`, with `m - x` formed from the
/// exact count.
#[rustfmt::skip]
pub(crate) fn count_deviance(x: u64, m: (f64, f64)) -> (f64, f64) {
    if x == 0 {
        return m;
    }
    let x = split_count(x);
    let (d, d_err) = two_sum(m.0, -x.0);
    deviance(x.0, m, two_sum(d, d_err + (m.1 - x.1)))
}

/// `ln(k!) - (k ln k - k)` for a count `k`, 0 for `k = 0`.
#[rustfmt::skip]
pub(crate) fn stirling_term(k: u64) -> f64 {
    if k == 0 {
        return 0.0;
    }
    let k = k as f64;
    0.5 * (2.0 * f64_consts::PI * k).ln() + stirling_remainder(k)
}

/// The sum of the weights as an unevaluated sum, after multiplying each by the power of 2 that is
/// returned with it, so that nothing overflows or underflows.
#[rustfmt::skip]
pub(crate) fn total_weight(weights: impl Iterator<Item = f64> + Clone) -> (f64, (f64, f64)) {
    let total = |unit: f64| {
        let (hi, lo) = weights.clone().fold((0.0, 0.0), |(hi, lo), w| {
            let (hi, err) = two_sum(hi, unit * w);
            (hi, lo + err)
        });
        two_sum(hi, lo)
    };
    let sum: f64 = weights.clone().sum();
    let unit = if sum == f64::INFINITY {
        1.0 / 18446744073709551616.0
    } else if sum < 1e-270 {
        BOOST
    } else {
        1.0
    };
    (unit, total(unit))
}

/// The probability `w / total` and its rounding error, or where it is no normal number, 2^64 times
/// its square root.
#[rustfmt::skip]
pub(crate) fn weight_ratio(w: f64, unit: f64, total: (f64, f64)) -> (f64, f64) {
    let (p, rest) = sum_quotient((unit * w, 0.0), total);
    if p.is_normal() {
        (p, rest)
    } else {
        // `unit * w` can be 0 where `w` is not
        let scale = 18446744073709551616.0 * unit.sqrt();
        (p, scale * w.sqrt() / total.0.sqrt())
    }
}

/// `ln p` from the `2^64 sqrt(p)` of `weight_ratio`.
#[rustfmt::skip]
pub(crate) fn ln_of_root(root: f64) -> f64 {
    2.0 * root.ln() - 128.0 * f64_consts::LN_2
}

/// The quantile of a distribution on all counts from 0 on, or an error where no `u64` holds it.
#[rustfmt::skip]
pub(crate) fn unbounded_quantile<D: DiscreteCDF<u64, f64>>(
    dist: &D,
    p: f64,
) -> Result<u64, InverseCdfError> {
    if !(0.0..=1.0).contains(&p) {
        return Err(InverseCdfError::ArgumentOutOfRange);
    }
    if p == 1.0 {
        return Err(InverseCdfError::QuantileOutOfRange);
    }
    let k = dist.inverse_cdf(p);
    let reached = if p <= 0.5 {
        dist.cdf(k) >= p
    } else {
        dist.sf(k) <= 1.0 - p
    };
    if k == u64::MAX && !reached {
        Err(InverseCdfError::QuantileOutOfRange)
    } else {
        Ok(k)
    }
}

/// `ln p` for a probability `p` and its complement `q`, from the smaller one.
#[rustfmt::skip]
pub(crate) fn ln_of_smaller<T: Float>(p: T, q: T) -> T {
    if q < p { (-q).ln_1p() } else { p.ln() }
}

#[rustfmt::skip]
pub(crate) fn power_density(shape: f64, x: f64, (y, z): (f64, f64), damped: bool) -> f64 {
    let (power, power_lo) = quotient_power(y, z, shape);
    let (e, e_lo) = if damped {
        (power, power_lo)
    } else {
        (0.0, 0.0)
    };
    if e > 3000.0 {
        // The other factors are below 1e640.
        return 0.0;
    }
    let (factor, rest) = (shape / x, power_lo / power - e_lo);
    if factor.is_normal() && power.is_normal() && (factor * power).is_normal() && e < 700.0 {
        // What the rounding of shape / x costs.
        let rest = rest + (-factor).mul_add(x, shape) / shape;
        return factor * power * (-e).exp() * (1.0 + rest);
    }
    let fourth_root = |v: f64| v.sqrt().sqrt();
    let (root, rest) = if power.is_normal() {
        (fourth_root(power), rest)
    } else {
        (quotient_power(y, z, 0.25 * shape).0, 0.0)
    };
    let root = fourth_root(shape) / fourth_root(x) * root * (-0.25 * e).exp();
    (root * root) * (root * root) * (1.0 + rest)
}

#[rustfmt::skip]
pub(crate) fn ln_power_density(shape: f64, x: f64, (y, z): (f64, f64), damped: bool) -> f64 {
    let value = power_density(shape, x, (y, z), damped);
    if value.is_normal() {
        return value.ln();
    }
    let e = if damped {
        let (power, power_lo) = quotient_power(y, z, shape);
        power + power_lo
    } else {
        0.0
    };
    if e == f64::INFINITY {
        return f64::NEG_INFINITY;
    }
    let ratio = y / z;
    let ln_ratio = if ratio.is_normal() {
        ratio.ln()
    } else {
        y.ln() - z.ln()
    };
    shape * ln_ratio + shape.ln() - x.ln() - e
}
