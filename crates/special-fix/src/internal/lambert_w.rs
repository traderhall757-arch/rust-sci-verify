//! The Lambert W function where the approximations of `lambert_w` lose digits.

use core::f64::consts::E;

#[allow(unused_imports)]
use crate::primitive::Primitive;

/// -1/e is the sum of these two.
const NEG_INV_E: f64 = -0.36787944117144233;
const NEG_INV_E_REST: f64 = 1.2428753672788363e-17;

/// W_0 from its series next to the branch point -1/e and next to its zero, and from `lambert_w`
/// elsewhere.
pub(crate) fn lambert_w0(x: f64) -> f64 {
    let distance = (x - NEG_INV_E) - NEG_INV_E_REST;
    if distance <= 1e-3 {
        polynomial((2.0 * E * distance).sqrt(), &BRANCH_POINT)
    } else if x.abs() <= 0.02 {
        x * polynomial(x, &MACLAURIN)
    } else {
        lambert_w::lambert_w0(x)
    }
}

/// W_-1 from its series next to the branch point -1/e, and from `lambert_w` elsewhere.
pub(crate) fn lambert_wm1(x: f64) -> f64 {
    let distance = (x - NEG_INV_E) - NEG_INV_E_REST;
    if distance <= 1e-3 {
        polynomial(-(2.0 * E * distance).sqrt(), &BRANCH_POINT)
    } else {
        lambert_w::lambert_wm1(x)
    }
}

/// The polynomial with these coefficients, the one of the highest power first.
fn polynomial(x: f64, coefficients: &[f64]) -> f64 {
    coefficients.iter().fold(0.0, |sum, &c| sum * x + c)
}

/// The coefficients of p^13 to p^0 in the series of W_0 at p = sqrt(2 (e x + 1)) and of W_-1 at
/// -p (DLMF 4.13.6).
const BRANCH_POINT: [f64; 14] = [
    0.0010262633205076071,
    -0.0015769303446867841,
    0.0024408779911439826,
    -0.0038112980348919993,
    0.006014543252956118,
    -0.009616892024299432,
    0.01563563253233392,
    -0.02598471487360376,
    0.044502314814814814,
    -0.07962962962962963,
    0.1527777777777778,
    -0.3333333333333333,
    1.0,
    -1.0,
];

/// (-n)^(n - 1) / n! for n = 14 to 1, the series of W_0(x) / x (DLMF 4.13.5)
const MACLAURIN: [f64; 14] = [
    -9104.500241158019,
    3741.4497029592385,
    -1551.1605194805195,
    649.7871723434745,
    -275.5731922398589,
    118.62522321428571,
    -52.01269841269841,
    23.343055555555555,
    -10.8,
    5.208333333333333,
    -2.6666666666666665,
    1.5,
    -1.0,
    1.0,
];
