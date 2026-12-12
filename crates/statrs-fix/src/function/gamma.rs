//! `digamma` with a Taylor series at its positive root and an exact
//! reflection (finding 031).

use core::f64::consts as f64_consts;
use statrs::function::evaluate;

/// The positive root of digamma, x0 = 1.46163214496836234126..., split
/// into the nearest double and the remainder.
#[rustfmt::skip]
const DIGAMMA_ROOT_HI: f64 = 1.4616321449683622;

#[rustfmt::skip]
const DIGAMMA_ROOT_LO: f64 = 9.549995429965697e-17;

/// Taylor coefficients of digamma(x0 + t) / t (DLMF 5.15.1, mpmath).
#[rustfmt::skip]
const DIGAMMA_ROOT_TAYLOR: [f64; 25] = [
    0.9676722454476212,
    -0.4427631689835921,
    0.258499760955651,
    -0.16394270544240652,
    0.10782405069126237,
    -0.07219956125645471,
    0.04880428816414311,
    -0.03316112647484736,
    0.022597648232218104,
    -0.01542476590494896,
    0.010538791616612175,
    -0.007204534386356869,
    0.004926781395729853,
    -0.003369801655439328,
    0.002305126326734928,
    -0.0015769367714301972,
    0.0010788252019162967,
    -0.0007380709389960052,
    0.000504953265834602,
    -0.0003454680251063077,
    0.00023635601564027053,
    -0.00016170622091974803,
    0.0001106337276874741,
    -7.569179582195066e-05,
    5.178575795222081e-05,
];

/// The digamma function, the derivative of ln Gamma: Algorithm AS 103
/// with a Taylor series around its positive root and the reflection
/// formula DLMF 5.5.4 for x < 0.
#[rustfmt::skip]
pub fn digamma(x: f64) -> f64 {
    let c = 12.0;
    let d1 = -0.57721566490153286;
    let d2 = 1.6449340668482264365;
    let s = 1e-6;
    let s3 = 1.0 / 12.0;
    let s4 = 1.0 / 120.0;
    let s5 = 1.0 / 252.0;
    let s6 = 1.0 / 240.0;
    let s7 = 1.0 / 132.0;

    if x == f64::NEG_INFINITY || x.is_nan() {
        return f64::NAN;
    }
    if x <= 0.0 && x.floor() == x {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        // cot(pi x) has period 1, so it is evaluated at the exact distance r
        // from the nearest integer: pi * x loses that distance for large |x|.
        let r = x - x.round();
        return digamma(1.0 - x) + f64_consts::PI / (-f64_consts::PI * r).tan();
    }
    if (x - DIGAMMA_ROOT_HI).abs() <= 0.25 {
        // The recurrence below subtracts terms of about 1 to get a result
        // near 0, which loses all relative accuracy close to the root.
        let t = (x - DIGAMMA_ROOT_HI) - DIGAMMA_ROOT_LO;
        return t * evaluate::polynomial(t, &DIGAMMA_ROOT_TAYLOR);
    }
    if x <= s {
        return d1 - 1.0 / x + d2 * x;
    }

    let mut result = 0.0;
    let mut z = x;
    while z < c {
        result -= 1.0 / z;
        z += 1.0;
    }

    if z >= c {
        let mut r = 1.0 / z;
        result += z.ln() - 0.5 * r;
        r *= r;

        result -= r * (s3 - r * (s4 - r * (s5 - r * (s6 - r * s7))));
    }
    result
}
