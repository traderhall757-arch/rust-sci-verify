//! The regularized incomplete gamma function, with the parts of it that the incomplete beta
//! function shares, and the digamma and trigamma functions.
//!
//! Equation numbers are those of the NIST Digital Library of Mathematical Functions,
//! <https://dlmf.nist.gov/> (DLMF).

use core::f64::consts::PI;

use libm::copysign;

use crate::primitive::Primitive;

/// The regularized lower incomplete gamma function P(a, x) for `a > 0` and `x >= 0`, and NaN
/// elsewhere.
///
/// For `a >= 20` and `|x - a| <= 0.4 a` from Temme's uniform asymptotic expansion, otherwise from
/// the series DLMF 8.7.1 (`x <= a + 1`) or as one minus Legendre's continued fraction DLMF 8.9.2.
/// Both take the factor `x^a e^-x / Gamma(a)` in the form of DiDonato and Morris, which avoids the
/// cancellation of `a ln x - x - ln Gamma(a)` for a large `a`.
pub(crate) fn inc_gamma(a: f64, x: f64) -> f64 {
    if !(a > 0.0 && x >= 0.0) {
        return f64::NAN;
    }
    if x == 0.0 {
        return 0.0;
    }
    if x == f64::INFINITY {
        return 1.0;
    }
    if a == f64::INFINITY {
        return 0.0;
    }
    if use_temme(a, x) {
        let tail = gamma_temme(a, x);
        return if x < a { tail } else { 1.0 - tail };
    }
    if x <= a + 1.0 {
        gamma_series(a, x)
    } else {
        1.0 - gamma_fraction(a, x)
    }
}

/// The regularized upper incomplete gamma function Q(a, x) for `0 < a <= 1` and `x > 0`.
pub(super) fn upper_inc_gamma(a: f64, x: f64) -> f64 {
    if x >= a + 1.0 {
        gamma_fraction(a, x)
    } else if a <= 0.5 {
        gamma_upper_small_a(a, x)
    } else {
        1.0 - gamma_series(a, x)
    }
}

/// P(a, x) from the series DLMF 8.7.1 for `0 < x <= a + 1`, where its terms decrease from the
/// start.
fn gamma_series(a: f64, x: f64) -> f64 {
    let mut term = 1.0 / a;
    let mut sum = term;
    let mut n = a;
    while term >= sum * f64::EPSILON {
        n += 1.0;
        term *= x / n;
        sum += term;
    }
    sum * gamma_power_terms(a, x)
}

/// Q(a, x) from the even part of Legendre's continued fraction DLMF 8.9.2 for `x >= a + 1`, where
/// the partial denominators and the ratios of the recurrences are positive.
fn gamma_fraction(a: f64, x: f64) -> f64 {
    let mut b = x + 1.0 - a;
    let mut c = f64::INFINITY;
    let mut d = 1.0 / b;
    let mut value = d;
    for n in 1..1000 {
        let n = f64::from(n);
        b += 2.0;
        let numerator = n * (a - n);
        c = b + numerator / c;
        d = 1.0 / (b + numerator * d);
        let change = c * d;
        value *= change;
        if (change - 1.0).abs() <= f64::EPSILON {
            break;
        }
    }
    value * gamma_power_terms(a, x)
}

/// Q(a, x) for `0 < a <= 1/2` and `0 < x < a + 1`, where P(a, x) can be close to 1. From the series
/// of P (DLMF 8.7.1 with 8.2.1),
///
/// `Q = 1 - x^a / Gamma(1 + a) - x^a / Gamma(1 + a) a sum_(n >= 1) (-x)^n / (n! (a + n))`,
///
/// where `1 - x^a / Gamma(1 + a) = -expm1(a ln x - ln Gamma(1 + a))`. Both parts are of the size of
/// Q (DiDonato and Morris, 1986).
fn gamma_upper_small_a(a: f64, x: f64) -> f64 {
    let ln_power = a * x.ln() - (ln_gamma_near_two(a) - a.ln_1p());
    let mut power = 1.0;
    let mut sum = 0.0;
    for n in 1..25 {
        let n = f64::from(n);
        power *= -x / n;
        sum += power / (a + n);
    }
    -ln_power.exp_m1() - ln_power.exp() * a * sum
}

/// `x^a e^-x / Gamma(a)` for `a > 0` and `0 < x < inf`.
///
/// With `d = x - a` it is `R(a) exp(-a g(d / a))`, where `R(a) = a^a e^-a / Gamma(a)` and
/// `g(t) = t - ln(1 + t) >= 0`, so every term is of the size of the logarithm of the result
/// (DiDonato and Morris, Computation of the incomplete gamma function ratios and their inverse, ACM
/// TOMS 12 (1986) 377-393).
pub(super) fn gamma_power_terms(a: f64, x: f64) -> f64 {
    (ln_rgamma_scaled(a) - rlog1_scaled(a, x - a, (x / a).ln())).exp()
}

/// `n g(t)` with `t = d / n > -1` and `g(t) = t - ln(1 + t)`, given `l = ln(1 + t)`. For
/// `-1/2 <= t <= 1` from the series in `rlog1_near_zero`. Elsewhere `g(t)` is at least `0.19 |t|`,
/// so `d - n l` loses at most a few ulps.
pub(super) fn rlog1_scaled(n: f64, d: f64, l: f64) -> f64 {
    if d >= -0.5 * n && d <= n {
        rlog1_near_zero(n, d)
    } else {
        d - n * l
    }
}

/// `n g(d / n)` for `-1/2 <= d / n <= 1`, with `g(t) = t - ln(1 + t)`. With `s = t / (2 + t)`, so
/// `|s| <= 1/3`, `ln(1 + t) = 2 atanh(s)` (DLMF 4.37.24 with 4.6.1) and `t = 2 s / (1 - s)` give
/// `g(t) = 2 s^2 sum_k s^(2k) (1 + s (2k + 2) / (2k + 3))`, summed to 18 terms (the rest is below
/// 1e-17 relative). The terms do not cancel, so the relative error is a few ulps.
pub(super) fn rlog1_near_zero(n: f64, d: f64) -> f64 {
    let s = d / (2.0 * n + d);
    let s2 = s * s;
    let mut sum = 0.0;
    for k in (0..18).rev() {
        let k2 = 2.0 * f64::from(k);
        sum = sum * s2 + (1.0 + s * (k2 + 2.0) / (k2 + 3.0));
    }
    // In this order because for `n` near the largest double `2 n + d` overflows, which makes `s` 0.
    2.0 * (n * s2) * sum
}

/// `R(z) = z^z e^-z / Gamma(z)` for `z > 0`, without forming `z^z` or `Gamma(z)`. By Stirling's
/// formula (DLMF 5.11.1) it is `sqrt(z / (2 pi)) exp(-mu(z))`, which keeps its relative accuracy
/// for a large z.
pub(super) fn rgamma_scaled(z: f64) -> f64 {
    if z >= 10.0 {
        (z / (2.0 * PI)).sqrt() * (-stirling_rest(z)).exp()
    } else {
        ln_rgamma_scaled(z).exp()
    }
}

/// `ln R(z)`, see [`rgamma_scaled`].
pub(super) fn ln_rgamma_scaled(z: f64) -> f64 {
    if z >= 10.0 {
        0.5 * (z / (2.0 * PI)).ln() - stirling_rest(z)
    } else if z >= 0.5 {
        z * z.ln() - z - ln_gamma_below_ten(z)
    } else {
        // Gamma(z) = Gamma(2 + z) / (z (1 + z))
        z.ln() + (z * z.ln() - z - (ln_gamma_near_two(z) - z.ln_1p()))
    }
}

/// `ln Gamma(z)` for `1/2 <= z < 10`: the series DLMF 5.7.3 for `ln Gamma(2 + t)`, after the
/// recurrence `Gamma(z + 1) = z Gamma(z)` (DLMF 5.5.1) with exact shifts. Within 2 ulps of the true
/// value.
fn ln_gamma_below_ten(z: f64) -> f64 {
    if z <= 1.5 {
        // z - 1 is exact (Sterbenz's lemma).
        let t = z - 1.0;
        return ln_gamma_near_two(t) - t.ln_1p();
    }
    let (t, p) = shift_to_two(z);
    ln_gamma_near_two(t) + p.ln()
}

/// `ln Gamma(2 + t)` for `-1/2 <= t <= 1/2` from its Taylor series (DLMF 5.7.3 with
/// `ln Gamma(2 + t) = ln(1 + t) + ln Gamma(1 + t)`).
///
/// It is 0 at `t = 0` and keeps its relative accuracy there. The last of the 28 terms is below
/// 1e-17 of the first at the ends of the range, where the series converges most slowly.
pub(super) fn ln_gamma_near_two(t: f64) -> f64 {
    let mut s = 0.0;
    for &c in LN_GAMMA_NEAR_TWO.iter().rev() {
        s = s * t + c;
    }
    s * t
}

/// The remainder of Stirling's series for `z >= 10` (DLMF 5.11.1),
/// `ln Gamma(z) - (z - 1/2) ln z + z - ln(2 pi) / 2 = sum_k B_2k / (2k (2k - 1) z^(2k - 1))`, with
/// 8 terms: for `z >= 10` the first omitted term is below 2e-18.
pub(super) fn stirling_rest(z: f64) -> f64 {
    let w = 1.0 / (z * z);
    let mut s = 0.0;
    for &c in STIRLING.iter().rev() {
        s = s * w + c;
    }
    s / z
}

/// `stirling_rest(z) - stirling_rest(z + a)` for `z >= 10` and `a > 0`, to full relative accuracy
/// also where `z + a` rounds to `z`.
pub(super) fn stirling_rest_decrease(z: f64, a: f64) -> f64 {
    let ln_ratio = (a / z).ln_1p();
    let w = 1.0 / (z * z);
    let mut s = 0.0;
    for (k, &c) in STIRLING.iter().enumerate().rev() {
        // z^-m - (z + a)^-m = -z^-m expm1(-m ln(1 + a / z)) for m = 2 k + 1
        s = s * w - c * (-(2.0 * k as f64 + 1.0) * ln_ratio).exp_m1();
    }
    s / z
}

/// Whether [`gamma_temme`] is used: `a >= 20` and `|x - a| <= 0.4 a`. Near the mean the series and
/// the continued fraction need of the order of `sqrt(a)` terms; outside this region they converge
/// in fewer than 100.
fn use_temme(a: f64, x: f64) -> bool {
    a >= 20.0 && (x - a).abs() <= 0.4 * a
}

/// The smaller of `P(a, x)` and `Q(a, x)` (`P` for `x < a`, `Q` otherwise) for `a >= 20` and
/// `|x - a| <= 0.4 a`, from Temme's uniform asymptotic expansion (Temme, "The asymptotic expansion
/// of the incomplete gamma functions", SIAM J. Math. Anal. 10 (1979) 757-766; DLMF 8.12.3, 8.12.4
/// and 8.12.8 to 8.12.10): `Q = erfc(eta sqrt(a / 2)) / 2 + R`,
/// `P = erfc(-eta sqrt(a / 2)) / 2 - R`,
/// `R = exp(-a eta^2 / 2) / sqrt(2 pi a) sum_k c_k(eta) a^-k`, where `eta^2 / 2 = g((x - a) / a)`
/// with `g(t) = t - ln(1 + t)` and `eta` has the sign of `x - a`. `a eta^2 / 2` is formed from the
/// exact `x - a` (Sterbenz's lemma). `TEMME` holds the Taylor coefficients in `eta` of `c_0` to
/// `c_11`, exact rationals from the recurrence DLMF 8.12.9-8.12.10 rounded to double; 12 rows of 19
/// terms leave a truncation below 1e-17 of `R` here (`|eta| <= 0.471`, `a >= 20`).
fn gamma_temme(a: f64, x: f64) -> f64 {
    let d = x - a;
    let half_eta2_a = rlog1_near_zero(a, d);
    let eta = copysign((2.0 * half_eta2_a / a).sqrt(), d);
    let r = (-half_eta2_a).exp() / (2.0 * PI * a).sqrt() * temme_sum(a, eta);
    // erfc(y) is exp(-y * y) times a smooth factor, with y * y formed from
    // the rounded y = sqrt(a eta^2 / 2): exp(y * y - a eta^2 / 2) (an exact
    // difference of close numbers) puts back the exponent itself.
    let y = half_eta2_a.sqrt();
    let half_erfc = 0.5 * y.erfc() * (y * y - half_eta2_a).exp();
    if d < 0.0 {
        half_erfc - r
    } else {
        half_erfc + r
    }
}

/// The sum `sum_k c_k(eta) a^-k` of [`gamma_temme`], from the rows of `TEMME`.
fn temme_sum(a: f64, eta: f64) -> f64 {
    let mut sum = 0.0;
    for row in TEMME.iter().rev() {
        let mut ck = 0.0;
        for &coef in row.iter().rev() {
            ck = ck * eta + coef;
        }
        sum = sum / a + ck;
    }
    sum
}

/// `(t, p)` with `Gamma(z) = p Gamma(2 + t)` and `|t| <= 1/2`, for `1.5 <= z < 10`.
fn shift_to_two(z: f64) -> (f64, f64) {
    let mut t = z;
    let mut p = 1.0;
    while t >= 2.5 {
        t -= 1.0;
        p *= t;
    }
    (t - 2.0, p)
}

/// The digamma function: a Taylor series around its positive root, the recurrence DLMF 5.5.2 up to
/// 8 with the asymptotic series DLMF 5.11.2, and the reflection formula DLMF 5.5.4 for an argument
/// below 0. Negative infinity at the poles.
pub(crate) fn digamma(x: f64) -> f64 {
    if x <= 0.0 {
        // The cotangent has period 1, so it is evaluated at the exact distance from the nearest
        // integer: pi * x would lose that distance for a large |x|.
        let distance = x - x.round();
        if distance == 0.0 {
            return f64::NEG_INFINITY;
        }
        return digamma(1.0 - x) - PI / (PI * distance).tan();
    }
    let t = (x - DIGAMMA_ROOT_HI) - DIGAMMA_ROOT_LO;
    if t.abs() <= 0.25 {
        // The recurrence would subtract terms of about 1 to get a result near 0.
        return t * polynomial(t, &DIGAMMA_ROOT_TAYLOR);
    }
    if x <= 8.0 {
        return digamma(x + 1.0) - x.recip();
    }
    let t = x.recip();
    let w = t * t;
    x.ln() - 0.5 * t - w * polynomial(w, &DIGAMMA_ASYMPTOTIC)
}

/// B_2k / (2k) for k = 1 to 8 (DLMF 5.11.2).
const DIGAMMA_ASYMPTOTIC: [f64; 8] = [
    1.0 / 12.0,
    -1.0 / 120.0,
    1.0 / 252.0,
    -1.0 / 240.0,
    5.0 / 660.0,
    -691.0 / 32760.0,
    1.0 / 12.0,
    -3617.0 / 8160.0,
];

/// The trigamma function: the recurrence DLMF 5.15.5 up to 8 with the asymptotic series DLMF
/// 5.15.8, and the reflection formula DLMF 5.15.6 for a negative argument. Infinity at the poles.
pub(crate) fn trigamma(mut x: f64) -> f64 {
    if x <= 0.0 {
        let cosecant = PI / (PI * (x - x.round())).sin();
        return cosecant * cosecant - trigamma(1.0 - x);
    }
    let mut psi = 0.0;
    while x <= 8.0 {
        psi += x.recip() * x.recip();
        x += 1.0;
    }
    let t = x.recip();
    let w = t * t;
    psi + t + 0.5 * w + t * w * polynomial(w, &TRIGAMMA_ASYMPTOTIC)
}

/// B_2k for k = 1 to 8 (DLMF 5.15.8).
const TRIGAMMA_ASYMPTOTIC: [f64; 8] = [
    0.16666666666666666,
    -0.03333333333333333,
    0.023809523809523808,
    -0.03333333333333333,
    0.07575757575757576,
    -0.2531135531135531,
    1.1666666666666667,
    -7.092156862745098,
];

/// The polynomial with these coefficients, the constant one first.
fn polynomial(x: f64, coefficients: &[f64]) -> f64 {
    coefficients.iter().rev().fold(0.0, |sum, &c| sum * x + c)
}

/// The positive root of digamma, x0 = 1.46163214496836234126..., split into the nearest double and
/// the remainder.
const DIGAMMA_ROOT_HI: f64 = 1.4616321449683622;

const DIGAMMA_ROOT_LO: f64 = 9.549995429965697e-17;

/// Taylor coefficients of digamma(x0 + t) / t (DLMF 5.15.1, mpmath).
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

/// Taylor coefficients of `ln Gamma(2 + t)` (DLMF 5.7.3): `1 - gamma` and
/// `(-1)^k (zeta(k) - 1) / k` for `k = 2..28`, computed with mpmath.
pub(super) const LN_GAMMA_NEAR_TWO: [f64; 28] = [
    0.42278433509846713,
    0.3224670334241132,
    -0.0673523010531981,
    0.020580808427784546,
    -0.007385551028673986,
    0.0028905103307415234,
    -0.001192753911703261,
    0.0005096695247430425,
    -0.00022315475845357939,
    9.945751278180853e-05,
    -4.492623673813314e-05,
    2.050721277567069e-05,
    -9.439488275268397e-06,
    4.374866789907488e-06,
    -2.039215753801366e-06,
    9.55141213040742e-07,
    -4.492469198764566e-07,
    2.1207184805554665e-07,
    -1.0043224823968099e-07,
    4.7698101693639804e-08,
    -2.2711094608943164e-08,
    1.0838659214896955e-08,
    -5.183475041970047e-09,
    2.4836745438024785e-09,
    -1.1921401405860912e-09,
    5.731367241678862e-10,
    -2.7595228851242334e-10,
    1.330476437424449e-10,
];

/// `B_2k / (2k (2k - 1))` for `k = 1..8` (DLMF 5.11.1, Bernoulli numbers from DLMF 24.2).
const STIRLING: [f64; 8] = [
    0.08333333333333333,
    -0.002777777777777778,
    0.0007936507936507937,
    -0.0005952380952380953,
    0.0008417508417508417,
    -0.0019175269175269176,
    0.00641025641025641,
    -0.029550653594771242,
];

/// Taylor coefficients in `eta` of Temme's `c_0(eta)` to `c_11(eta)` (DLMF 8.12.8-8.12.10), one row
/// per `k`: exact rationals rounded to double.
const TEMME: [[f64; 19]; 12] = [
    [
        -0.3333333333333333,
        0.08333333333333333,
        -0.014814814814814815,
        0.0011574074074074073,
        0.0003527336860670194,
        -0.0001787551440329218,
        3.919263178522438e-05,
        -2.185448510679992e-06,
        -1.85406221071516e-06,
        8.296711340953087e-07,
        -1.7665952736826078e-07,
        6.707853543401498e-09,
        1.0261809784240309e-08,
        -4.382036018453353e-09,
        9.14769958223679e-10,
        -2.5514193994946248e-11,
        -5.830772132550426e-11,
        2.4361948020667415e-11,
        -5.0276692801141755e-12,
    ],
    [
        -0.001851851851851852,
        -0.003472222222222222,
        0.0026455026455026454,
        -0.0009902263374485596,
        0.00020576131687242798,
        -4.018775720164609e-07,
        -1.8098550334489977e-05,
        7.64916091608111e-06,
        -1.6120900894563446e-06,
        4.647127802807434e-09,
        1.378633446915721e-07,
        -5.752545603517705e-08,
        1.1951628599778148e-08,
        -1.7543241719747647e-11,
        -1.0091543710600413e-09,
        4.162792991842583e-10,
        -8.56390702649298e-11,
        6.067215101604758e-14,
        7.1624989648114856e-12,
    ],
    [
        0.004133597883597883,
        -0.0026813271604938273,
        0.0007716049382716049,
        2.0093878600823047e-06,
        -0.0001073665322636516,
        5.2923448829120125e-05,
        -1.2760635188618728e-05,
        3.423578734096138e-08,
        1.3721957309062934e-06,
        -6.298992138380055e-07,
        1.4280614206064242e-07,
        -2.0477098421990866e-10,
        -1.409252991086752e-08,
        6.228974084922022e-09,
        -1.3670488396617114e-09,
        9.428356159014678e-13,
        1.2872252400089318e-10,
        -5.5645956134363323e-11,
        1.197593554636698e-11,
    ],
    [
        0.0006494341563786008,
        0.00022947209362139917,
        -0.0004691894943952557,
        0.00026772063206283885,
        -7.561801671883977e-05,
        -2.396505113867297e-07,
        1.1082654115347302e-05,
        -5.6749528269915965e-06,
        1.4230900732435883e-06,
        -2.7861080291528143e-11,
        -1.6958404091930278e-07,
        8.099464905388083e-08,
        -1.9111168485973655e-08,
        2.3928620439808118e-12,
        2.0620131815488797e-09,
        -9.460496661855133e-10,
        2.1541049775774907e-10,
        -1.388823336813903e-14,
        -2.1894761681963938e-11,
    ],
    [
        -0.0008618882909167117,
        0.0007840392217200666,
        -0.0002990724803031902,
        -1.4638452578843418e-06,
        6.641498215465122e-05,
        -3.968365047179435e-05,
        1.1375726970678419e-05,
        2.507497226237533e-10,
        -1.6954149536558305e-06,
        8.907507532205309e-07,
        -2.292934834000805e-07,
        2.956794137544049e-11,
        2.8865829742708783e-08,
        -1.4189739437803219e-08,
        3.4463580499464896e-09,
        -2.3024517174528067e-13,
        -3.9409233028046403e-10,
        1.86023389685045e-10,
        -4.356323005056618e-11,
    ],
    [
        -0.00033679855336635813,
        -6.972813758365857e-05,
        0.0002772753244959392,
        -0.00019932570516188847,
        6.797780477937208e-05,
        1.419062920643967e-07,
        -1.3594048189768693e-05,
        8.018470256334202e-06,
        -2.291481176508095e-06,
        -3.252473551298454e-10,
        3.4652846491085265e-07,
        -1.8447187191171344e-07,
        4.8240967037894184e-08,
        -1.7989466721743514e-14,
        -6.306194500013523e-09,
        3.162417628774568e-09,
        -7.840924253697429e-10,
        5.192679165254041e-15,
        9.358944242306784e-11,
    ],
    [
        0.0005313079364639922,
        -0.0005921664373536939,
        0.0002708782096718045,
        7.902353232660328e-07,
        -8.153969367561969e-05,
        5.61168275310625e-05,
        -1.8329116582843375e-05,
        -3.0796134506033047e-09,
        3.465155368803609e-06,
        -2.0291327396058603e-06,
        5.788792863149004e-07,
        2.338630673826657e-13,
        -8.828600746330484e-08,
        4.7435958880408125e-08,
        -1.2545415020710383e-08,
        8.649648858010293e-14,
        1.6846058979264062e-09,
        -8.575492823577594e-10,
        2.1598224929232125e-10,
    ],
    [
        0.00034436760689237765,
        5.171790908260592e-05,
        -0.00033493161081142234,
        0.0002812695154763237,
        -0.00010976582244684731,
        -1.2741009095484485e-07,
        2.7744451511563645e-05,
        -1.8263488805711332e-05,
        5.7876949497350525e-06,
        4.93875893393627e-10,
        -1.0595367014026043e-06,
        6.166714376110408e-07,
        -1.7562973359060463e-07,
        -1.297447328701544e-12,
        2.695423606288966e-08,
        -1.4578352908731272e-08,
        3.887645959386175e-09,
        -3.881002251019412e-17,
        -5.327994173877286e-10,
    ],
    [
        -0.0006526239185953094,
        0.0008394987206720873,
        -0.000438297098541721,
        -6.969091458420552e-07,
        0.00016644846642067547,
        -0.00012783517679769218,
        4.629953263691304e-05,
        4.557909867922708e-09,
        -1.0595271125805195e-05,
        6.783342904865167e-06,
        -2.1075476666258803e-06,
        -1.7213731432817144e-11,
        3.773587741611098e-07,
        -2.1867506700122867e-07,
        6.220228804018927e-08,
        6.597703826733e-16,
        -9.590386497425686e-09,
        5.213214492280807e-09,
        -1.3991589583935709e-09,
    ],
    [
        -0.0005967612901927463,
        -7.204895416020011e-05,
        0.0006782308837667328,
        -0.0006401475260262758,
        0.00027750107634328704,
        1.819700838046515e-07,
        -8.479507117068503e-05,
        6.105192082501531e-05,
        -2.1073920183404862e-05,
        -8.858589014125599e-10,
        4.5284535953805374e-06,
        -2.8427815022504407e-06,
        8.708234177864641e-07,
        3.6886101871706966e-12,
        -1.534469519070206e-07,
        8.862466778790695e-08,
        -2.5184812301826817e-08,
        -1.0225912098215092e-14,
        3.896947075815478e-09,
    ],
    [
        0.0013324454494800656,
        -0.0019144384985654776,
        0.0011089369134596636,
        9.9324041226423e-07,
        -0.0005087450129309319,
        0.00042735056665392886,
        -0.00016858853767910798,
        -8.1301893922785e-09,
        4.5284402370562144e-05,
        -3.127053674781734e-05,
        1.044986828530338e-05,
        4.8435226265680926e-11,
        -2.148256587345626e-06,
        1.329369701097492e-06,
        -4.029569309210103e-07,
        -1.756787766632329e-13,
        7.014504316366825e-08,
        -4.040787734999483e-08,
        1.1474026743371964e-08,
    ],
    [
        0.001579727660730835,
        0.00016251626278391583,
        -0.0020633421035543276,
        0.00213896861856891,
        -0.0010108559391263003,
        -3.99127055299192e-07,
        0.0003623502508476469,
        -0.00028143901463712157,
        0.00010449513336495887,
        2.12114184918303e-09,
        -2.5779417251947842e-05,
        1.7281818956040464e-05,
        -5.641377387290428e-06,
        -1.1024320105776174e-11,
        1.1223224418895174e-06,
        -6.869339637952674e-07,
        2.0653236975414888e-07,
        4.6714772409838506e-14,
        -3.5609886164949055e-08,
    ],
];
