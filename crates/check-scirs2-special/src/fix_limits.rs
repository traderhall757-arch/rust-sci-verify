//! `scirs2_special_fix` where the datasets do not look: each way of computing 2F1, the changes from one
//! method to another, the errors, and infinite or NaN arguments. The values are mpmath's, at 60 digits or more.

use std::f64::consts::PI;

use num_complex::Complex64;
use scirs2_special_fix::{
    beta, betaln, boxcox, ellipk, expit, faddeeva_complex, fresnel, hyp2f1, inv_boxcox, k0,
    lambert_w, lambert_w_real, loggamma_complex, logit, logsumexp,
};

const INF: f64 = f64::INFINITY;
const NAN: f64 = f64::NAN;

/// Whether `value` is `expected`, but for `tolerance` relative to it.
#[track_caller]
fn close(value: f64, expected: f64, tolerance: f64) {
    let error = (value - expected).abs();
    assert!(
        value.to_bits() == expected.to_bits()
            || (expected.is_finite() && error <= tolerance * expected.abs()),
        "{value:e}, not {expected:e}"
    );
}

/// The same for a complex number and its modulus.
#[track_caller]
fn close_complex(value: Complex64, (re, im): (f64, f64), tolerance: f64) {
    let expected = Complex64::new(re, im);
    let error = (value - expected).norm();
    assert!(
        error <= tolerance * expected.norm(),
        "{value}, not {expected}"
    );
}

/// The series, the two series in 1 - z with c - a - b far from a whole number, close to one and at one,
/// each as the way out when the terms of the other cancel, and Pfaff's transformation.
#[test]
pub(crate) fn hyp2f1_in_every_way() {
    let whole = 2.7_f64;
    let cases = [
        // The way that is taken first cancels.
        (
            -27.260417594978193,
            41.82607938473549,
            32.22913067069183,
            0.7210666423117315,
            -3.097729416270595e-17,
        ),
        (
            55.63501624893914,
            380.13622977284047,
            544.9596590682418,
            0.9194804762173938,
            4.430955681185778e26,
        ),
        (
            355.353784232983,
            340.02819509505593,
            695.3555299865197,
            0.8390259053996976,
            2.8844656216090012e107,
        ),
        (
            51.28474346262709,
            47.590556391347704,
            47.80785090129791,
            -0.47381948751442127,
            2.51922583155119e-9,
        ),
        // Large results and small ones
        (
            46.83732165269923,
            -53.59409433994473,
            27.392818431700945,
            0.8256947622123283,
            -3.693445346317631e-30,
        ),
        (
            -57.7938390577488,
            52.86557916630092,
            20.88545720400228,
            0.9876129570416879,
            1.2384338587821398e-37,
        ),
        (2.0, 3.0, 1.5, 0.9999999999999999, 1.0213047436975253e56),
        // Next to the places where the method changes
        (0.5, 1.5, 3.0, -0.5, 0.8978312410764205),
        (0.5, 1.5, 3.0, -0.51, 0.8961517788920517),
        (0.5, 1.5, 2.0, 0.75, 1.605062101395547),
        (0.5, 1.5, 2.0, 0.76, 1.6252457965844442),
        (0.5, 1.5, 1.0, 0.999999, 636622.2532731895),
        // c - a - b is 2, or close to it
        (0.3, 0.4, whole, 0.95, 1.0601359578556209),
        (0.3, 0.4, whole + 1e-9, 0.95, 1.0601359578249496),
        (0.3, 0.4, whole + 1e-7, 0.95, 1.0601359547885054),
        // c < 0
        (1.5, 2.5, -0.5, 0.9, -924649.9878332351),
        (-0.5, -1.5, -2.5, 0.6, 0.8221921916437787),
        (2.5, -0.5, -3.25, -3.0, -0.7200240695501852),
        // The ends of the range
        (0.5, 1.5, 3.0, -1e300, 1.69765272631355e-150),
        (1.0, 2.0, 3.0, 1e-300, 1.0),
        (1.5, 0.5, 2.5, 1.0, 2.356194490192345),
        (-1.5, 0.5, -0.25, 1.0, 1.370839743133391),
        (-0.5, -2.5, -1.5, 1.0, 0.0),
        (300.5, -0.5, 301.0, 1.0, 0.032532854483054395),
        // Polynomials
        (-2.0, 1.5, -0.5, -1e5, -150000599999.0),
        (-6.0, 4.5, 3.5, 0.4, -0.006665142857142861),
        // The largest parameters
        (1e6, 0.5, 1e6, 0.5, std::f64::consts::SQRT_2),
        // A gamma function reached over more factors than a product in the range of numbers has
        (-150.25, -60.375, -200.5, 1.0, -7.517588411454437e-66),
        // Close to the largest number, and beyond it
        (20.5, 30.25, 1.5, 0.99999999, INF),
        (15.0, 60.25, 1.5, 0.999875, 2.867347272238687e301),
        // Close to the smallest number
        (30.25, 30.75, 31.0, -1e10, 1.0737637235562227e-302),
    ];
    for (a, b, c, z, expected) in cases {
        for (a, b) in [(a, b), (b, a)] {
            let value = hyp2f1(a, b, c, z).unwrap_or_else(|e| panic!("{e}"));
            close(value, expected, 2.3e-16);
        }
    }
}

/// No value where the function has none, is complex or infinite, or where the terms cancel too far or are too many.
#[test]
fn hyp2f1_has_errors() {
    let message = |a, b, c, z| hyp2f1(a, b, c, z).unwrap_err().to_string();
    for (c, z) in [(0.0, 0.5), (-3.0, 0.5), (1.0, 1.5), (2.0, 1.0), (1.5, 1.0)] {
        let text = message(0.5, 1.5, c, z);
        assert!(text.contains("Domain"), "{c} {z}: {text}");
    }
    assert!(message(0.5, 1.5, 5.0, 1.5).contains("complex for z > 1"));
    for (a, b, c, z) in [
        (
            -41.850006043467246,
            41.5392969088944,
            1.2589299224567867,
            0.7764657595570165,
        ),
        (
            31.22267637796587,
            -48.063008543665724,
            -5.065328353422579,
            0.5621854067956074,
        ),
        (-30.0, 40.5, 3.5, 0.4),
        (1.1e6, 0.5, 0.5, 0.5),
        (0.5, 1.1e6, 0.5, 0.5),
        (0.5, 0.5, 1.1e6, 0.5),
        (0.5, 0.5, 0.5, -INF),
        (-200_000.0, 0.5, 0.75, 0.5),
        (INF, 0.5, 0.75, 0.5),
    ] {
        let text = message(a, b, c, z);
        assert!(text.contains("cancel too far"), "{a} {b} {c} {z}: {text}");
    }
    for i in 0..4 {
        let mut x = [0.5; 4];
        x[i] = NAN;
        assert!(hyp2f1(x[0], x[1], x[2], x[3]).unwrap().is_nan(), "{x:?}");
    }
    assert_eq!(hyp2f1(0.5_f32, 1.5, 3.0, -7.0).unwrap(), 0.507_054_58);
    assert_eq!(hyp2f1(NAN, 1.0, 1.0, 0.0).unwrap(), 1.0);
}

/// w(z) next to the axes, at the nodes of the rule, below the axis, and far out.
#[test]
fn faddeeva_at_its_limits() {
    for (x, y, w) in [
        (0.0, 0.0, (1.0, 0.0)),
        (26.0, -0.5, (-0.00041807397222147914, 0.021707627300421403)),
        (3.0, 7.0, (0.06786259500710994, 0.02859826734818112)),
        (2.5583, 0.0, (0.0014374294137164284, 0.24437424431488222)),
        (6.1395, 3e-3, (4.682149027436576e-5, 0.09316605923426759)),
        (1e-20, -4.0, (17772220.904016286, 1.4217776836050946e-12)),
        (-9.0, 5.9, (0.028966658149438326, -0.04380396263845582)),
        (40.0, -41.0, (2.964990039150601e35, 5.311784556424335e34)),
        (1e200, 1e-200, (0.0, 5.641895835477563e-201)),
    ] {
        close_complex(faddeeva_complex(Complex64::new(x, y)), w, 1e-14);
    }
    for (x, y) in [(NAN, 1.0), (1.0, NAN), (NAN, INF), (INF, NAN)] {
        let w = faddeeva_complex(Complex64::new(x, y));
        assert!(w.re.is_nan() && w.im.is_nan());
    }
    for (x, y) in [(INF, 0.0), (-INF, 1.0), (1.0, INF), (f64::MAX, f64::MAX)] {
        let w = faddeeva_complex(Complex64::new(x, y));
        assert!(w.norm() < 1e-300, "{x} {y}: {w}");
    }
}

/// S and C on both sides of 1.5, for tiny and infinite x, and for negative x.
#[test]
fn fresnel_at_its_limits() {
    for (x, s, c) in [
        (1.5, 0.6975049600820931, 0.4452611760398215),
        (1.51, 0.6934614219159762, 0.43611616803601727),
        (5.0, 0.49919138191711687, 0.5636311887040122),
        (0.2, 0.004187609161656763, 0.19992105759445308),
        (1e-150, 0.0, 1e-150),
        (1e200, 0.5, 0.5),
        (INF, 0.5, 0.5),
    ] {
        for sign in [1.0, -1.0] {
            let value = fresnel(sign * x).unwrap();
            close(value.0 + 0.0, sign * s + 0.0, 4e-16);
            close(value.1, sign * c, 4e-16);
        }
    }
    assert_eq!(fresnel(0.0).unwrap(), (0.0, 0.0));
    assert!(fresnel(NAN).is_err());
}

/// W next to the changes of the method, on far branches, and at 0, infinity and NaN.
#[test]
fn lambert_w_at_its_limits() {
    let w = |k, (x, y), tol| lambert_w(Complex64::new(x, y), k, tol).unwrap();
    for (k, z, expected) in [
        (1, (-0.4, -0.05), (-1.1852525736777875, 0.5782567902667953)),
        (-1, (-0.4, -0.05), (-2.9786061710813874, -7.344331811651129)),
        (1, (-0.4, 0.05), (-2.9786061710813874, 7.344331811651129)),
        (-1, (-0.3, 0.0), (-1.7813370234216277, 0.0)),
        (-1, (-0.05, 0.0), (-4.499755288523487, 0.0)),
        (1, (-0.05, 0.0), (-5.181427265851955, 7.232315605151521)),
        (-1, (-0.05, 0.3), (-2.3473796174043438, -2.1463370256363623)),
        (-1, (-0.5, 0.0), (-0.7940236323446894, -0.7701117505103791)),
        (1, (1e-3, 0.0), (-9.194206240963478, 3.505888180961929)),
        (0, (-1.0, 0.0), (-0.31813150520476413, 1.3372357014306895)),
        (0, (9.9, 0.0), (1.7391425517333516, 0.0)),
        (0, (10.1, 0.0), (1.7518583086574586, 0.0)),
        (0, (0.25, -2.0), (0.7134075896985284, -0.6828933313642134)),
        (5, (3.0, 4.0), (-1.8170058918466274, 30.713334137004896)),
        (-5, (3.0, 4.0), (-1.7547636279545493, -28.85710104741841)),
        (-1, (-5e-324, 0.0), (-751.0615595398791, 0.0)),
    ] {
        // Any tolerance gives every digit: it is limited, and the last step doubles the digits.
        for tol in [1.0, 1e-8, 1e-15, 0.0] {
            close_complex(w(k, z, tol), expected, 1e-15);
        }
    }
    for x in [-0.3, -0.05, -1e-3, -1e-100] {
        assert_eq!(w(-1, (x, 0.0), 1e-8).im, 0.0, "{x}");
    }
    assert_eq!(w(0, (0.0, 0.0), 1e-8), Complex64::new(0.0, 0.0));
    for k in [-1, 1, 4] {
        assert_eq!(w(k, (0.0, 0.0), 1e-8), Complex64::new(-INF, 0.0));
    }
    for (k, z, im) in [
        (0, (INF, 0.0), 0.0),
        (0, (-INF, 0.0), PI),
        (2, (0.0, INF), 4.5 * PI),
        (-1, (0.0, -INF), -2.5 * PI),
    ] {
        let value = w(k, z, 1e-8);
        assert_eq!(value.re, INF);
        close(value.im, im, 1e-15);
    }
    for z in [(NAN, 0.0), (0.0, NAN)] {
        assert!(w(0, z, 1e-8).re.is_nan() && w(0, z, 1e-8).im.is_nan());
    }
    assert!(lambert_w_real(-0.4, 1e-8).is_err());
    assert!(lambert_w_real(-1.0 / std::f64::consts::E, 1e-8).is_err());
    close(
        lambert_w_real(9.9, 1e-8).unwrap(),
        1.7391425517333516,
        1e-15,
    );
}

/// K0 on both sides of 2, where it underflows, and at 0, infinity and below 0.
#[test]
fn k0_at_its_limits() {
    for (x, expected) in [
        (2.0, 0.11389387274953344),
        (2.0000001, 0.11389385876294619),
        (700.5, 2.831351923709973e-306),
        (740.0, 2e-323),
        (0.0, INF),
        (-1.0, INF),
        (INF, 0.0),
    ] {
        close(k0(x), expected, 1e-14);
    }
}

/// log Γ in each part of the plane, on the real axis and at the poles.
#[test]
fn loggamma_at_its_limits() {
    let g = |x, y| loggamma_complex(Complex64::new(x, y));
    for (x, y, expected) in [
        (-2.5, 1e-3, (-0.05624848611288207, -9.4236748041107)),
        (0.25, -7.0, (-10.562953339040002, -6.230160500529651)),
        (1.4, 0.35, (-0.18131858025775582, -0.014619801849820615)),
        (2.0, -0.5, (-0.07937372352967449, -0.21958931009537835)),
        (-4.0, 1e-291, (666.8742082309193, -14.137166941154069)),
        (-7.0, 3e-290, (658.1259033185397, -23.56194490192345)),
        (12.0, 5.0, (16.447817227941698, 12.362380349778682)),
        (4.0, 0.0, (1.791759469228055, 0.0)),
        (-2.5, 0.0, (-0.056243716497674054, -3.0 * PI)),
        (-2.5, -1e-3, (-0.05624848611288207, 9.4236748041107)),
    ] {
        close_complex(g(x, y), expected, 2e-14);
    }
    for x in [0.0, -1.0, -20.0] {
        assert_eq!(g(x, 0.0), Complex64::new(INF, 0.0));
    }
    for (x, y) in [(NAN, 1.0), (1.0, NAN)] {
        assert!(g(x, y).re.is_nan() && g(x, y).im.is_nan());
    }
}

/// The beta function where a + b overflows, at infinity, and next to 0.
#[test]
fn beta_at_its_limits() {
    let max = f64::MAX;
    for (a, b, logarithm) in [
        (1e300, max, -2.0007184997951635e301),
        (max, 1e300, -2.0007184997951635e301),
        (max, max, -INF),
        (2.0, INF, -INF),
        (INF, 2.0, -INF),
    ] {
        close(betaln(a, b), logarithm, 1e-15);
        assert_eq!(beta(a, b), 0.0);
    }
    // 1/a + 1/b, 1/a, and 1/a where Γ(a) overflows
    close(beta(1e-308, 1e-308), INF, 0.0);
    close(beta(1.5e-308, 1.5e-308), 2.0 / 1.5e-308, 1e-15);
    close(beta(1e-300, 3.0), 1e300, 1e-15);
    close(beta(6e-309, 3.0), 1.0 / 6e-309, 1e-15);
    // Arguments of other signs are the release's.
    assert_eq!(beta(-0.5, 1.5), scirs2_special::beta(-0.5, 1.5));
    assert_eq!(betaln(2.5, -0.5), scirs2_special::betaln(2.5, -0.5));
}

/// The logistic function, the Box-Cox transformation and the logarithm of a sum at the ends of their ranges.
#[test]
fn elementary_functions_at_their_limits() {
    assert_eq!([expit(-INF), expit(INF), expit(0.0)], [0.0, 1.0, 0.5]);
    assert!(expit(NAN).is_nan());
    for p in [0.0, 1.0, -0.5, 1.5] {
        assert!(logit(p).is_err(), "{p}");
    }
    assert_eq!(logit(0.5).unwrap(), 0.0);
    close(logit(0.25).unwrap(), -(3.0_f64.ln()), 3e-16);
    close(logit(0.75).unwrap(), 3.0_f64.ln(), 3e-16);

    close(boxcox(3.0, 0.0).unwrap(), 3.0_f64.ln(), 0.0);
    close(boxcox(3.0, 2.0).unwrap(), 4.0, 0.0);
    close(boxcox(0.5, -1.0).unwrap(), -1.0, 3e-16);
    for (x, lambda) in [(0.0, 1.0), (-1.0, 1.0), (INF, 1.0), (1.0, INF), (1.0, NAN)] {
        assert!(boxcox(x, lambda).is_err(), "{x} {lambda}");
    }
    close(inv_boxcox(1.5, 0.0).unwrap(), 1.5_f64.exp(), 0.0);
    close(inv_boxcox(4.0, 2.0).unwrap(), 3.0, 5e-16);
    for (y, lambda) in [(-1.0, 1.0), (-2.0, 1.0), (INF, 1.0), (1.0, NAN)] {
        assert!(inv_boxcox(y, lambda).is_err(), "{y} {lambda}");
    }

    let sum = |x: &[f64]| logsumexp(x.into()).unwrap();
    assert_eq!(sum(&[-INF, -INF]), -INF);
    assert_eq!(sum(&[1.0, INF, -INF]), INF);
    close(sum(&[3.0, 3.0]), 3.0 + 2.0_f64.ln(), 3e-16);
    close(sum(&[-7.5]), -7.5, 0.0);
    assert!(logsumexp([].as_slice().into()).is_err());

    assert_eq!([ellipk(1.0), ellipk(0.0)], [INF, PI / 2.0]);
    assert!(ellipk(1.5_f64).is_nan());
}
