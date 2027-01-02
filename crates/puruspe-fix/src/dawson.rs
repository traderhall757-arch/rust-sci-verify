//! Dawson's integral.

use crate::{INV_SQRT_PI, utils::polynomial};

/// Dawson's integral for real values:
///
/// $$ F(x) = e^{-x^2} \int_0^x e^{t^2} dt $$
///
/// Accurate to a few units in the last place for every `x`.
#[rustfmt::skip]
pub fn dawson(x: f64) -> f64 {
    let ax = x.abs();
    if ax <= 0.5 {
        // DLMF 7.6.3
        x * polynomial(x * x, MACLAURIN)
    } else if ax <= 7. {
        rybicki(ax).copysign(x)
    } else {
        let t = 0.5 / x / x;
        0.5 / x * (1. + t * asymptotic(t))
    }
}

/// F(x) for 1/2 < x <= 7 by Rybicki's method (Computers in Physics 3 (1989) 85-87), the sum
///
/// $$ \frac{1}{\sqrt{\pi}} \sum_{n \text{ odd}} \frac{e^{-(x - n h)^2}}{n} $$
///
/// over the odd n next to x / h. Its error is about exp(-(pi / 2h)^2), 7e-18 for the step
/// h = 1/4, which also keeps x - n h exact.
#[rustfmt::skip]
fn rybicki(x: f64) -> f64 {
    const H: f64 = 0.25;
    let n0 = 2. * (x / (2. * H)).round();
    let rest = x - n0 * H;
    let mut factor = (2. * rest * H).exp();
    let step = factor * factor;
    let mut sum = 0.;
    for (i, weight) in WEIGHTS.iter().enumerate() {
        let n = 2. * i as f64 + 1.;
        sum += weight * (factor / (n0 + n) + 1. / (factor * (n0 - n)));
        factor *= step;
    }
    INV_SQRT_PI * (-rest * rest).exp() * sum
}

/// The sum of 1 * 3 * ... * (2k + 1) t^k. With t = 1 / (2 x^2) and x >= 7, the asymptotic
/// series DLMF 7.12.1 are
///
/// $$ 2 x F(x) = 1 + t \text{asymptotic}(t), \quad \sqrt{\pi} x \text{erfcx}(x) = 1 - t \text{asymptotic}(-t) $$
///
/// and the 20 terms leave less than 1e-16.
#[rustfmt::skip]
pub(crate) fn asymptotic(t: f64) -> f64 {
    polynomial(t, DOUBLE_FACTORIALS)
}

/// (-2)^k / (1 * 3 * ... * (2k + 1)) for k = 13 to 0
#[rustfmt::skip]
const MACLAURIN: [f64; 14] = [
    -3.8377564713691727e-11,
    5.180971236348383e-10,
    -6.476214045435479e-9,
    7.447646152250801e-8,
    -7.820028459863341e-7,
    7.4290270368701745e-6,
    -6.314672981339648e-5,
    0.0004736004736004736,
    -0.0030784030784030783,
    0.016931216931216932,
    -0.0761904761904762,
    0.26666666666666666,
    -0.6666666666666666,
    1.,
];

/// exp(-((2i + 1) / 4)^2) for i = 0 to 12
#[rustfmt::skip]
const WEIGHTS: [f64; 13] = [
    0.9394130628134758,
    0.569782824730923,
    0.2096113871510978,
    0.04677062238395898,
    0.006329715427485747,
    0.0005195746821548384,
    2.586810022265412e-5,
    7.811489408304491e-7,
    1.4307241918567688e-8,
    1.5893910094516368e-10,
    1.0709232382508077e-12,
    4.37661850287085e-15,
    1.0848552640429378e-17,
];

/// 1 * 3 * ... * (2k + 1) for k = 19 to 0
#[rustfmt::skip]
const DOUBLE_FACTORIALS: [f64; 20] = [
    3.1983098677287775e23,
    8.200794532637892e21,
    2.2164309547669976e20,
    6.33265987076285e18,
    1.9189878396251062e17,
    6190283353629375.,
    213458046676875.,
    7905853580625.,
    316234143225.,
    13749310575.,
    654729075.,
    34459425.,
    2027025.,
    135135.,
    10395.,
    945.,
    105.,
    15.,
    3.,
    1.,
];
