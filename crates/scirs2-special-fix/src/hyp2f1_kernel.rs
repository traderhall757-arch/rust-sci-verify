//! The Gauss hypergeometric function 2F1(a, b; c; z) for real arguments and z ≤ 1, in double-double
//! arithmetic (about 31 digits).
//!
//! Below 0 Pfaff's transformation leads to `w = z / (z − 1)` in (0, 1) (DLMF 15.8.1). Up to 3/4 the
//! power series converges fast enough (DLMF 15.2.1); above, two series in `1 − w` take its place
//! (DLMF 15.8.4). The coefficients of these have poles that cancel where `c − a − b` is a whole number.
//! Next to one, the function is computed at four shifted values of `b`, in which it is analytic, and
//! interpolated; the digits that the poles cost are there in double-double arithmetic.
//!
//! The terms of a series may cancel. Where they leave less than a double's accuracy, there is no result.

use crate::gamma::real_kernels::{
    Dd, HALF_LN_2PI_HI, HALF_LN_2PI_LO, LN2_HI, LN2_LO, scale_pow2, two_sum,
};

/// ln 2 in double-double
#[rustfmt::skip]
fn ln_2() -> Dd {
    Dd {
        hi: LN2_HI,
        lo: LN2_LO,
    }
}

/// ½ ln(2π) in double-double
#[rustfmt::skip]
fn half_ln_2pi() -> Dd {
    Dd {
        hi: HALF_LN_2PI_HI,
        lo: HALF_LN_2PI_LO,
    }
}

/// B_2k and 2k (2k − 1), k = 1..14, whose quotients are the coefficients of Stirling's series
/// (DLMF 5.11.1); numerator, denominator and factor are exact.
#[rustfmt::skip]
const BERNOULLI: [(f64, f64); 14] = [
    (1.0, 6.0),
    (-1.0, 30.0),
    (1.0, 42.0),
    (-1.0, 30.0),
    (5.0, 66.0),
    (-691.0, 2730.0),
    (7.0, 6.0),
    (-3617.0, 510.0),
    (43_867.0, 798.0),
    (-174_611.0, 330.0),
    (854_513.0, 138.0),
    (-236_364_091.0, 2730.0),
    (8_553_103.0, 6.0),
    (-23_749_461_029.0, 870.0),
];

/// The most terms of a power series that are added
#[rustfmt::skip]
const MAX_TERMS: u32 = 100_000;

/// The parameters are at most this large.
#[rustfmt::skip]
const MAX_PARAMETER: f64 = 1e6;

/// The distance of `c − a − b` from a whole number below which the function is interpolated in `b`, and
/// the step for that.
#[rustfmt::skip]
const CLOSE: f64 = 1.0 / 67_108_864.0;

#[rustfmt::skip]
const STEP: f64 = 1.0 / 16_777_216.0;

#[rustfmt::skip]
fn exact(x: f64) -> Dd {
    Dd::from_f64(x)
}

/// `amount * 2^exponent`
#[derive(Clone, Copy, Debug)]
#[rustfmt::skip]
struct Scaled {
    amount: Dd,
    exponent: i32,
}

#[rustfmt::skip]
impl Scaled {
    fn times(self, factor: Dd) -> Self {
        Self {
            amount: self.amount.mul(factor),
            ..self
        }
    }

    /// The amount for a larger exponent
    fn at(self, exponent: i32) -> Dd {
        let shift = (self.exponent - exponent).max(-2000);
        Dd {
            hi: scale_pow2(self.amount.hi, shift),
            lo: scale_pow2(self.amount.lo, shift),
        }
    }

    fn plus(self, other: Self) -> Self {
        let exponent = self.exponent.max(other.exponent);
        Self {
            amount: self.at(exponent).add(other.at(exponent)),
            exponent,
        }
    }

    fn value(self) -> f64 {
        scale_pow2(self.amount.value(), self.exponent.clamp(-2200, 2200))
    }
}

/// `e^x`
#[rustfmt::skip]
fn exp(x: Dd) -> Scaled {
    let exponent = (x.hi / LN2_HI).round();
    // r is at most 0.0055 in size, so that 12 terms of the series are enough for e^r − 1.
    let r = x.sub(ln_2().mul_f64(exponent)).mul_f64(1.0 / 64.0);
    let mut m = exact(0.0);
    for n in (1..=12).rev() {
        m = r.div(exact(f64::from(n))).mul(m.add(exact(1.0)));
    }
    // (1 + m)^2 − 1 = m (2 + m)
    for _ in 0..6 {
        m = m.mul(m.add(exact(2.0)));
    }
    Scaled {
        amount: m.add(exact(1.0)),
        exponent: exponent as i32,
    }
}

/// `ln x` for x > 0: one step of Newton's method for e^y = x, with its next two terms
#[rustfmt::skip]
fn ln(x: Dd) -> Dd {
    let y = x.hi.ln();
    let ratio = exp(exact(-y)).times(x);
    let rest = ratio.at(0).sub(exact(1.0));
    let square = rest.mul(rest);
    exact(y).add(rest).sub(square.mul_f64(0.5))
}

/// `ln |Γ(x)|` and the sign of Γ(x), or `None` at a pole
#[rustfmt::skip]
fn ln_gamma(x: Dd) -> Option<(Dd, f64)> {
    // Γ(x) = Γ(x + n) / (x (x + 1) ... (x + n − 1))
    let mut y = x;
    let mut product = exact(1.0);
    let mut logarithm = exact(0.0);
    let mut sign = 1.0;
    while y.hi < 20.0 {
        product = product.mul(y);
        if product.hi == 0.0 {
            return None;
        }
        if product.hi < 0.0 {
            sign = -sign;
            product = product.neg();
        }
        if product.hi > 1e200 {
            logarithm = logarithm.add(ln(product));
            product = exact(1.0);
        }
        y = y.add(exact(1.0));
    }
    logarithm = logarithm.add(ln(product));
    let inverse = exact(1.0).div(y);
    let square = inverse.mul(inverse);
    let mut series = exact(0.0);
    for (k, (numerator, denominator)) in (1..15).zip(BERNOULLI).rev() {
        let factor = f64::from(2 * k * (2 * k - 1));
        let coefficient = exact(numerator).div(exact(denominator * factor));
        series = series.mul(square).add(coefficient);
    }
    let stirling = y
        .sub(exact(0.5))
        .mul(ln(y))
        .sub(y)
        .add(half_ln_2pi())
        .add(series.mul(inverse));
    Some((stirling.sub(logarithm), sign))
}

/// A value, and the size of what was added up for it, which rounding errors are relative to
#[derive(Clone, Copy, Debug)]
#[rustfmt::skip]
struct Sum {
    value: Scaled,
    size: Scaled,
}

#[rustfmt::skip]
impl Sum {
    fn times(self, factor: Scaled) -> Self {
        let absolute = if factor.amount.hi < 0.0 {
            factor.amount.neg()
        } else {
            factor.amount
        };
        let exponent = |x: Scaled| x.exponent.saturating_add(factor.exponent);
        Self {
            value: Scaled {
                amount: self.value.amount.mul(factor.amount),
                exponent: exponent(self.value),
            },
            size: Scaled {
                amount: self.size.amount.mul(absolute),
                exponent: exponent(self.size),
            },
        }
    }

    fn plus(self, other: Self) -> Self {
        Self {
            value: self.value.plus(other.value),
            size: self.size.plus(other.size),
        }
    }

    /// Whether the terms have left the digits of a double when they cancelled
    fn holds(&self) -> bool {
        let exponent = self.value.exponent.max(self.size.exponent);
        let (value, size) = (self.value.at(exponent).hi, self.size.at(exponent).hi);
        value == 0.0 || value.abs() >= 1e-16 * size
    }
}

/// The power series of 2F1(a, b; c; x) for |x| ≤ 99/100, or for any x if a or b is 0, −1, −2, ...
#[rustfmt::skip]
fn series(a: Dd, b: Dd, c: Dd, x: Dd) -> Option<Sum> {
    let mut term = exact(1.0);
    let mut sum = term;
    let mut size = 1.0_f64;
    // Before this one the factors of a term can still change their signs.
    let settled = -a.hi.min(b.hi).min(c.hi);
    for k in 0..MAX_TERMS {
        let k = f64::from(k);
        let numerator = a.add(exact(k)).mul(b.add(exact(k))).mul(x);
        let factor = numerator.div(c.add(exact(k)).mul_f64(k + 1.0));
        term = term.mul(factor);
        sum = sum.add(term);
        size += term.hi.abs();
        // The terms left fall at least as fast as a geometric series.
        let ratio = factor.hi.abs().max(x.hi.abs());
        let rest = term.hi.abs() * ratio / (1.0 - ratio);
        if term.hi == 0.0 || (k > settled && ratio < 1.0 && rest <= 1e-31 * size) {
            let scaled = |amount| Scaled {
                amount,
                exponent: 0,
            };
            return size.is_finite().then(|| Sum {
                value: scaled(sum),
                size: scaled(exact(size)),
            });
        }
    }
    None
}

/// 2F1(a, b; c; x) from its two series in `y = 1 − x`, for y in (0, 3/4] and c − a − b not a whole number
/// (DLMF 15.8.4)
#[rustfmt::skip]
fn connection(a: Dd, b: Dd, c: Dd, y: Dd) -> Option<Sum> {
    let s = c.sub(a).sub(b);
    // Γ(c) Γ(±s) / (Γ(p) Γ(q)) times the series; 1 / Γ is 0 at a pole.
    let part = |s: Dd, p: Dd, q: Dd, a: Dd, b: Dd, power: Dd| {
        let zero = Scaled {
            amount: exact(0.0),
            exponent: 0,
        };
        let (Some((ln_p, sign_p)), Some((ln_q, sign_q))) = (ln_gamma(p), ln_gamma(q)) else {
            return Some(Sum {
                value: zero,
                size: zero,
            });
        };
        let (ln_c, sign_c) = ln_gamma(c)?;
        let (ln_s, sign_s) = ln_gamma(s)?;
        let logarithm = ln_c.add(ln_s).sub(ln_p).sub(ln_q).add(power);
        let factor = exp(logarithm).times(exact(sign_c * sign_s * sign_p * sign_q));
        Some(series(a, b, exact(1.0).sub(s), y)?.times(factor))
    };
    let (c_a, c_b) = (c.sub(a), c.sub(b));
    let first = part(s, c_a, c_b, a, b, exact(0.0))?;
    let second = part(s.neg(), a, b, c_a, c_b, s.mul(ln(y)))?;
    Some(first.plus(second))
}

/// The same with c − a − b as it comes
#[rustfmt::skip]
fn interpolated(a: Dd, b: Dd, c: Dd, y: Dd) -> Option<Sum> {
    let s = c.sub(a).sub(b);
    let distance = s.sub(exact(s.hi.round())).value();
    if distance.abs() >= CLOSE {
        return connection(a, b, c, y);
    }
    // (4 (f(1) + f(−1)) − (f(2) + f(−2))) / 6 is f(0) up to the fourth derivative.
    let at = |steps: f64| connection(a, b.add(exact(steps * STEP)), c, y);
    let near = at(1.0)?.plus(at(-1.0)?);
    let far = at(2.0)?.plus(at(-2.0)?);
    let third = exact(1.0).div(exact(3.0));
    let factor = |x: f64| Scaled {
        amount: third.mul_f64(x),
        exponent: 0,
    };
    Some(near.times(factor(2.0)).plus(far.times(factor(-0.5))))
}

/// 2F1(a, b; c; 1 − y) for y in (0, 3/2], or any y if a or b is 0, −1, −2, ...
#[rustfmt::skip]
fn from_distance(a: Dd, b: Dd, c: Dd, y: Dd) -> Option<Sum> {
    let direct = || series(a, b, c, exact(1.0).sub(y)).filter(Sum::holds);
    let through_one = || interpolated(a, b, c, y).filter(Sum::holds);
    if terminates(a) || terminates(b) {
        direct()
    } else if y.hi >= 0.25 {
        // Large parameters of both signs: the other series can cancel less.
        direct().or_else(|| (y.hi <= 0.75).then(through_one)?)
    } else {
        through_one().or_else(|| (y.hi >= 0.01).then(direct)?)
    }
}

/// Whether x is 0, −1, −2, ...
#[rustfmt::skip]
fn terminates(x: Dd) -> bool {
    x.hi <= 0.0 && x.hi == x.hi.round() && x.lo == 0.0
}

/// 2F1(a, b; c; z) for finite a, b, c and z ≤ 1, c not 0, −1, −2, ...; at z = 1 only where c > a + b or the
/// series terminates. `None` if the terms cancel too far or are too many.
#[rustfmt::skip]
pub(crate) fn hyp2f1(a: f64, b: f64, c: f64, z: f64) -> Option<f64> {
    if a.abs().max(b.abs()).max(c.abs()) > MAX_PARAMETER {
        return None;
    }
    let (a, b, c) = (exact(a), exact(b), exact(c));
    let distance = two_sum(1.0, -z);
    if terminates(a) || terminates(b) || (0.0..1.0).contains(&z) {
        return Some(from_distance(a, b, c, distance)?.value.value());
    }
    if z == 1.0 {
        // DLMF 15.4.20
        let (ln_c, sign_c) = ln_gamma(c)?;
        let (ln_s, sign_s) = ln_gamma(c.sub(a).sub(b))?;
        let (Some((ln_p, sign_p)), Some((ln_q, sign_q))) = (ln_gamma(c.sub(a)), ln_gamma(c.sub(b)))
        else {
            return Some(0.0);
        };
        let logarithm = ln_c.add(ln_s).sub(ln_p).sub(ln_q);
        return Some(exp(logarithm).value() * (sign_c * sign_s * sign_p * sign_q));
    }
    // (1 − z)^−a 2F1(a, c − b; c; z / (z − 1)), whose distance from 1 is 1 / (1 − z), and the same with
    // a and b exchanged. One can cancel where the other does not.
    let transformed = |a: Dd, b: Dd| {
        let y = exact(1.0).div(distance);
        let power = exp(ln(distance).mul(a).neg());
        Some(from_distance(a, c.sub(b), c, y)?.times(power))
    };
    let value = if z >= -0.5 {
        from_distance(a, b, c, distance).or_else(|| transformed(a, b))
    } else {
        transformed(a, b)
    };
    Some(value.or_else(|| transformed(b, a))?.value.value())
}
