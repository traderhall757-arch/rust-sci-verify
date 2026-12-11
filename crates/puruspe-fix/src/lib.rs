//! `puruspe::betai`, `puruspe::ln_gamma`, `puruspe::gammp`, `puruspe::gammq`
//! and `puruspe::erfc` from puruspe 0.4.4 with the fixes in
//! `fixes/puruspe/` applied in order
//! (`0001-Fix-betai-for-large-a-and-b.patch`,
//! `0002-Make-ln_gamma-accurate-for-all-real-arguments.patch`,
//! `0003-Form-the-betai-prefactor-without-large-logarithms.patch`, then
//! `0004-Form-the-incomplete-gamma-prefactor-without-large-logarithms.patch`),
//! so the harness can verify them before they are offered upstream. Root
//! causes and evidence: `findings/001-puruspe-betai.md`,
//! `findings/033-puruspe-ln-gamma.md`, `findings/002-puruspe-gammp.md` and
//! `findings/034-puruspe-gammp-shortcuts.md`. `erfc` is unchanged upstream
//! code, copied because the new `gammp` and `gammq` call it.
//!
//! **Source and license.** The items below are copied verbatim from puruspe
//! 0.4.4 (<https://github.com/Axect/puruspe>, commit `f3eb94b`) after
//! applying the patches: `betai`, `betacf`, `betaiapprox`,
//! `beta_power_terms`, `sum_and_error`, `rlog1_scaled`, `rlog1_near_zero`
//! and `SWITCH` from `src/beta.rs`; `EPS`, `FPMIN`, `Y` and `W` from
//! `src/lib.rs`; `ln_gamma`, `ln_gamma_near_two`, `ln_gamma_stirling_rest`,
//! `rgamma_scaled`, the `LN_GAMMA_*` coefficients, `gammp`, `gammq`, `gser`,
//! `gcf`, `gamma_power_terms`, `use_temme`, `gamma_temme` and `TEMME` from
//! `src/gamma.rs`; `erfc`, `erfccheb`, `NCOEF` and `COF` from
//! `src/error.rs`.
//! puruspe is MIT OR Apache-2.0, Copyright (c) 2021 Tae Geun Kim; its MIT
//! license text is in `LICENSE-MIT-puruspe`. The `betai` algorithms follow
//! Numerical Recipes, 3rd ed., section 6.4; the patched switch point
//! a / (a + b) is the one Boost.Math's `ibeta_imp` uses for a, b >= 1. The
//! prefactor x^a (1 - x)^b / B(a, b) (patch 0003) is written from the
//! formulas of DiDonato and Morris, ACM TOMS 18 (1992) 360-373 (BRCOMP and
//! RLOG1), and Temme, Special Functions (1996), section 11.3, with the
//! idea of Boost.Math's `ibeta_power_terms` of forming the bases minus one;
//! Knuth's two-sum (TAOCP vol. 2, 4.2.2) and DLMF 4.37.24, 4.6.1, 5.11.1
//! and 5.11.3 for the pieces. Only ideas and published formulas are used;
//! no Boost, TOMS or other code is copied. The new `ln_gamma` is written
//! from the DLMF formulas named in its documentation (5.5.3, 5.7.3,
//! 5.11.1), with coefficients computed by mpmath; no other implementation
//! is copied. `gammp` and `gammq` (patch 0004) keep Numerical Recipes'
//! series and continued fraction (3rd ed., section 6.2) for the sums, form
//! the prefactor x^a e^-x / Gamma(a) as R(a) exp(-a g((x - a) / a)) from
//! DiDonato and Morris, ACM TOMS 12 (1986) 377-393, with g(t) = t - ln(1 + t)
//! from the beta prefactor's helpers, and for a >= 20 and |x - a| <= 0.4 a
//! use Temme's uniform expansion (SIAM J. Math. Anal. 10 (1979) 757-766;
//! DLMF 8.12.3-8.12.10) with 12 coefficient functions computed as exact
//! rationals from those formulas. Only ideas and published formulas are
//! used; no Boost, TOMS or other code is copied. `scripts/check_fixes.py` (CI) checks that the copies equal
//! the patched upstream source, so the code tested here is the code in the
//! patches.
//!
//! **Verified accuracy.** `betai`: relative error against mpmath at most
//! 2.1e-12 on the `betainc` grid (1 of 639 points above 1e-12), 3.0e-13 on
//! `betainc_large` (none of 208, out to 30 standard deviations) and
//! 5.0e-11 on `betainc_switch` (12 of 186); reports in
//! `reports/puruspe-fix-0.1.0.md`, and CI asserts 3e-12, 4e-13 and 6e-11.
//! On 6000 random inputs (finding 001) the worst is 1.3e-11 where a or
//! b <= 3000 and 1.4e-13 where both exceed 3000; the prefactor itself is
//! within 2.7e-16 at every failing point. What remains is rounding in the
//! continued fraction for small b with x near 1 and close to the mean; see
//! finding 001. Not covered by the grid: a and b above 1e5 or non-integer
//! above 3000 (a one-off check at a = 1e9 + 0.1, b = 3001.3 gave up to
//! 4.5e-10 within 3 standard deviations of the mean, from rounding of the
//! quadrature nodes next to x = 1). `ln_gamma`: see its documentation.
//! `gammp` and `gammq`: relative error against mpmath at most 7.7e-14 on
//! `gammainc` (192 points), 8.9e-14 on `gammainc_large` (51, a up to 1e8),
//! 1.7e-13 on `gamma_cdf` and 2.3e-13 on `gamma_sf` (538 each), none above
//! 1e-12; CI asserts 8e-14, 1e-13, 2e-13 and 3e-13. On 6,300 random inputs
//! (finding 002; a log-uniform from 0.01 to 1e8, x near and far from a) the
//! worst is 2.8e-13 for P and 3.4e-13 for Q. Not covered by the grid: a
//! below 0.01, where Q = 1 - P for x < a + 1 loses about eps / Q (finding
//! 034). `erfc`: at most 7.7e-14 on the `erfc` grid, as upstream.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(clippy::float_cmp, clippy::needless_range_loop)]

use core::f64::consts::PI;

#[rustfmt::skip]
const SWITCH: usize = 3000;

#[rustfmt::skip]
const EPS: f64 = f64::EPSILON;
#[rustfmt::skip]
const FPMIN: f64 = f64::MIN_POSITIVE / EPS;
#[rustfmt::skip]
const Y: [f64; 18] = [
    0.0021695375159141994,
    0.011413521097787704,
    0.027972308950302116,
    0.051_727_015_600_492_42,
    0.082_502_225_484_340_94,
    0.12007019910960293,
    0.164_152_833_007_524_7,
    0.21442376986779355,
    0.27051082840644336,
    0.33199876341447887,
    0.39843234186401943,
    0.46931971407375483,
    0.544_136_055_566_579_7,
    0.622_327_452_880_310_8,
    0.703_315_004_655_971_7,
    0.786_499_107_683_134_5,
    0.871_263_896_190_615_2,
    0.956_981_801_526_291_4,
];
#[rustfmt::skip]
const W: [f64; 18] = [
    0.005_565_719_664_244_557,
    0.012_915_947_284_065_42,
    0.020181515297735382,
    0.027298621498568734,
    0.034_213_810_770_299_54,
    0.040_875_750_923_643_26,
    0.047_235_083_490_265_58,
    0.053_244_713_977_759_69,
    0.058_860_144_245_324_8,
    0.064_039_797_355_015_48,
    0.068_745_323_835_736_41,
    0.072_941_885_005_653_09,
    0.076_598_410_645_870_64,
    0.079_687_828_912_071_67,
    0.082_187_266_704_339_7,
    0.084_078_218_979_661_95,
    0.085_346_685_739_338_72,
    0.085_983_275_670_394_82,
];

/// The regularized incomplete beta function
/// I_x(a, b) = B(x; a, b) / B(a, b), for a > 0, b > 0 and 0 <= x <= 1.
///
/// # Panics
///
/// If a <= 0, b <= 0 or x is outside [0, 1] (as upstream).
#[rustfmt::skip]
pub fn betai(a: f64, b: f64, x: f64) -> f64 {
    assert!(a > 0f64 && b > 0f64, "Bad a or b in routine betai");
    assert!((0f64..=1f64).contains(&x), "Bad x in routine betai");
    if x == 0f64 || x == 1f64 {
        return x;
    }
    let switch = SWITCH as f64;
    if a > switch && b > switch {
        // Near the mean the continued fraction needs of the order of
        // sqrt(a + b) terms, so the quadrature is used there. Beyond 5
        // standard deviations the fraction converges in a few dozen terms,
        // while the integrand becomes too steep for the quadrature's fixed
        // nodes (relative errors up to 1e-5 on results near 1e-290).
        let mu = a / (a + b);
        let sd = (a * b / ((a + b).powi(2) * (a + b + 1f64))).sqrt();
        if (x - mu).abs() <= 5f64 * sd {
            return betaiapprox(a, b, x);
        }
    }
    let bt = beta_power_terms(a, b, x);
    if x < a / (a + b) {
        bt * betacf(a, b, x) / a
    } else {
        1f64 - bt * betacf(b, a, 1f64 - x) / b
    }
}

#[rustfmt::skip]
fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let qab = a + b;
    let qap = a + 1f64;
    let qam = a - 1f64;
    let mut c = 1f64;
    let mut d = 1f64 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1f64 / d;
    let mut h = d;
    for m in 1..10000 {
        let m = m as f64;
        let m2 = 2f64 * m;
        let mut aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1f64 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1f64 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1f64 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1f64 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1f64 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1f64 / d;
        let del = d * c;
        h *= del;
        if (del - 1f64).abs() <= EPS {
            break;
        }
    }
    h
}

#[rustfmt::skip]
fn betaiapprox(a: f64, b: f64, x: f64) -> f64 {
    let a1 = a - 1f64;
    let b1 = b - 1f64;
    let mu = a / (a + b);
    let (c, c_err) = sum_and_error(a, b);
    let mut t = (a * b / ((a + b).powi(2) * (a + b + 1f64))).sqrt();
    let xu = if x > a / (a + b) {
        if x >= 1f64 {
            return 1f64;
        }
        1f64.min((mu + 10f64 * t).max(x + 5f64 * t))
    } else {
        if x <= 0f64 {
            return 0f64;
        }
        0f64.max((mu - 10f64 * t).min(x - 5f64 * t))
    };
    // The integrand t^(a-1) (1-t)^(b-1) / B(a, b) is split as
    // R(a) R(b) / R(c) c^2 / (a b) times
    // exp((a - 1) ln(t / mu) + (b - 1) ln((1 - t) / (1 - mu))) with the
    // exact mean mu = a / c. As in beta_power_terms, with e = c t - a,
    // (a - 1) ln(1 + e / a) + (b - 1) ln(1 - e / b)
    // = e / b - e / a - (a - 1) g(e / a) - (b - 1) g(-e / b),
    // so the large terms a ln(t / mu) and b ln(...) are never rounded. The
    // nodes lie within 10 standard deviations of the mean (betai uses this
    // only for x within 5), so |e / a| and |e / b| are at most
    // 10 sqrt(b / (a c)) < 10 / sqrt(a) < 0.19 for a, b > 3000.
    let mut sum = 0f64;
    for j in 0..18 {
        t = x + (xu - x) * Y[j];
        let e = t.mul_add(c, -a) + t * c_err;
        let ga = rlog1_near_zero(a, e) / a;
        let gb = rlog1_near_zero(b, -e) / b;
        sum += W[j] * (e / b - e / a - a1 * ga - b1 * gb).exp();
    }
    let ans = sum
        * (xu - x)
        * (rgamma_scaled(a) * rgamma_scaled(b) / rgamma_scaled(c))
        * (c / a)
        * (c / b);
    if x > mu {
        1f64 - ans
    } else {
        -ans
    }
}

/// x^a (1 - x)^b / B(a, b) for a, b > 0 and 0 < x < 1.
///
/// Forming the logarithms of the factors separately, as in
/// `ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a ln x + b ln(1 - x)`,
/// rounds terms that can be far larger than their sum (1e6 at a = 1e5), and
/// the exponential turns that absolute error into a relative one. With
/// c = a + b and d = c x - a, the value equals
///
/// R(a) R(b) / R(c) exp(-(a g(d / a) + b g(-d / b))),
///
/// where R(z) = z^z e^-z / Gamma(z) (see `rgamma_scaled`) and
/// g(t) = t - ln(1 + t) >= 0, because a (d / a) + b (-d / b) = 0. Every
/// term is now of the size of the result's logarithm. This is the form of
/// DiDonato and Morris, ACM TOMS 18 (1992) 360-373 (BRCOMP, with their
/// RLOG1 = g), with Stirling's series for R as in Temme, Special Functions
/// (1996), section 11.3; d = x b - (1 - x) a is the base of the power terms
/// minus one, as Boost.Math's `ibeta_power_terms` forms it. No code is
/// copied. d is formed with a fused multiply-add and the rounding error of
/// a + b, so it is accurate next to the mean x = a / (a + b), where its
/// terms cancel.
#[rustfmt::skip]
fn beta_power_terms(a: f64, b: f64, x: f64) -> f64 {
    let (c, c_err) = sum_and_error(a, b);
    let d = x.mul_add(c, -a) + x * c_err;
    // ln(1 + d / a) = ln(x c / a) and ln(1 - d / b) = ln((1 - x) c / b), used
    // where those bases are far from 1; 1 - x is within an ulp for x < 1/2.
    // The bases overflow only for subnormal a or b, where n g(t) is then d.
    let e = rlog1_scaled(a, d, (x * c / a).min(f64::MAX).ln())
        + rlog1_scaled(b, -d, ((1f64 - x) * c / b).min(f64::MAX).ln());
    rgamma_scaled(a) * rgamma_scaled(b) / rgamma_scaled(c) * (-e).exp()
}

/// a + b and its rounding error (Knuth's two-sum, TAOCP vol. 2, 4.2.2).
#[rustfmt::skip]
fn sum_and_error(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bv = s - a;
    (s, (a - (s - bv)) + (b - bv))
}

/// n g(t) with t = d / n > -1 and g(t) = t - ln(1 + t), given l = ln(1 + t).
///
/// For -1/2 <= t <= 1 from the series in `rlog1_near_zero`. Elsewhere g(t)
/// is at least 0.19 |t|, so n g(t) = d - n l loses at most a few ulps; l
/// must then be formed from the original variables, not from 1 + t, which
/// is inaccurate next to t = -1.
#[rustfmt::skip]
pub(crate) fn rlog1_scaled(n: f64, d: f64, l: f64) -> f64 {
    if d >= -0.5 * n && d <= n {
        rlog1_near_zero(n, d)
    } else {
        d - n * l
    }
}

/// n g(d / n) for -1/2 <= d / n <= 1, with g(t) = t - ln(1 + t). With
/// s = t / (2 + t), so |s| <= 1/3, ln(1 + t) = 2 atanh(s) (DLMF 4.37.24
/// with 4.6.1) and t = 2 s / (1 - s) give
/// g(t) = 2 s^2 sum_k s^(2k) (1 + s (2k + 2) / (2k + 3)),
/// summed to 18 terms (the rest is below 1e-17 relative). All terms have
/// the sign of the first or are smaller than it, so there is no
/// cancellation and the relative error is a few ulps.
#[rustfmt::skip]
pub(crate) fn rlog1_near_zero(n: f64, d: f64) -> f64 {
    let s = d / (2f64 * n + d);
    let s2 = s * s;
    let mut sum = 0f64;
    for k in (0..18).rev() {
        let k2 = 2f64 * k as f64;
        sum = sum * s2 + (1f64 + s * (k2 + 2f64) / (k2 + 3f64));
    }
    2f64 * n * s2 * sum
}

/// The natural logarithm of the gamma function, ln Gamma(z), from
/// `fixes/puruspe/0002-Make-ln_gamma-accurate-for-all-real-arguments.patch`.
///
/// Methods (all from DLMF, no code copied): for 0 < z < 1.5 the series
/// DLMF 5.7.3 for ln Gamma(2 + t) in t = z - 1 (exact) or t = z, minus
/// ln(1 + t) (and ln z); for 1.5 <= z < 10 the same series after the
/// recurrence Gamma(z + 1) = z Gamma(z) (DLMF 5.5.1) with exact shifts; for
/// z >= 10 Stirling's series DLMF 5.11.1 with 8 terms, its leading product
/// compensated with a fused multiply-add; for z < 0 the reflection formula
/// DLMF 5.5.3 with the sine's argument reduced exactly.
///
/// NaN where Gamma(z) < 0 (z < 0 with an odd floor: the logarithm is not
/// real), +infinity at the poles z = 0, -1, -2, ... and where the value
/// overflows (z above about 2.55e305).
///
/// **Verified accuracy.** On the 885 points of the `gammaln` grid where
/// Gamma(z) > 0 or z is a pole: within 2 ulps of the correctly rounded
/// mpmath value for 0.5 <= z < 1.5 and within 1 ulp elsewhere, worst
/// relative error 3.4e-16 (CI asserts the ulp limits and 1e-15). Off the
/// grid, 16,871 random points (Python `random.Random(20261210)`, see
/// finding 033): at most 4.6e-16 (4 ulps, next to the minimum at 1.4616)
/// for z > 0, and 2.5e-15 for z < 0, where the reflection subtracts terms larger than the result:
/// next to the zeros of ln Gamma (two in each interval (-2k, -2k + 1) for
/// k >= 2) that absolute error of a few ulps of the terms becomes a larger
/// relative one, as the `gammaln` tolerance reason explains.
#[rustfmt::skip]
pub fn ln_gamma(z: f64) -> f64 {
    if z <= 0f64 {
        // Reflection formula (DLMF 5.5.3) with ln Gamma(1 - z) = ln(-z) + ln Gamma(-z):
        // ln Gamma(z) = ln(pi / |sin(pi z)|) - ln(-z) - ln Gamma(-z).
        // f = z - floor(z) is exact, and so is 1 - f for f >= 1/2, so the sine
        // is accurate next to the poles.
        let n = z.floor();
        if n == z {
            return f64::INFINITY;
        }
        if n % 2f64 != 0f64 {
            return f64::NAN;
        }
        let f = z - n;
        let s = (PI * f.min(1f64 - f)).sin();
        return PI.ln() - s.ln() - (-z).ln() - ln_gamma(-z);
    }
    if z < 0.5 {
        // ln Gamma(z) = ln Gamma(2 + z) - ln(1 + z) - ln(z), without rounding 1 + z.
        return ln_gamma_near_two(z) - z.ln_1p() - z.ln();
    }
    if z < 1.5 {
        // z - 1 is exact (Sterbenz), so the zero at z = 1 is resolved.
        let t = z - 1f64;
        return ln_gamma_near_two(t) - t.ln_1p();
    }
    if z < 10f64 {
        // Gamma(z) = Gamma(t) t (t + 1) ... (z - 1) with t in [1.5, 2.5]; every
        // subtraction is exact.
        let mut t = z;
        let mut p = 1f64;
        for _ in 0..8 {
            if t > 2.5 {
                t -= 1f64;
                p *= t;
            }
        }
        return ln_gamma_near_two(t - 2f64) + p.ln();
    }
    // Stirling's series (DLMF 5.11.1), written as
    // (z - 1/2)(ln z - 1) + ln(2 pi) / 2 - 1/2 + sum_k B_2k / (2k (2k - 1) z^(2k - 1))
    // so that it does not overflow before the result does.
    let a = z - 0.5;
    let b = z.ln() - 1f64;
    if z >= 4503599627370496f64 {
        // From 2^52 on the result exceeds 1.6e17, and the rest of the series
        // (below 1) is less than half an ulp of it.
        return a * b;
    }
    let s = LN_GAMMA_STIRLING_CONST + ln_gamma_stirling_rest(z);
    // (z - 1/2)(ln z - 1) rounded to a double is off by up to about an ulp of
    // the result, a large absolute error for large z (2e-10 at z = 2e5), and
    // the beta and incomplete gamma prefactors subtract such values. Both
    // parts of that error are recovered: the rounding of the product exactly
    // (fused multiply-add), and the error e of the rounded ln z from
    // z exp(-ln z) = exp(e) = 1 + e. a = z - 1/2 and b = ln z - 1 are exact.
    let e = z.mul_add((-z.ln()).exp(), -1f64);
    let p = a * b;
    p + (a.mul_add(b, -p) + (a * e + s))
}

#[rustfmt::skip]
fn ln_gamma_near_two(t: f64) -> f64 {
    let mut s = 0f64;
    for &c in LN_GAMMA_NEAR_TWO.iter().rev() {
        s = s * t + c;
    }
    s * t
}

/// The remainder of Stirling's series for z >= 10 (DLMF 5.11.1),
/// ln Gamma(z) - (z - 1/2) ln z + z - ln(2 pi) / 2
/// = sum_k B_2k / (2k (2k - 1) z^(2k - 1)), with 8 terms: for z >= 10 the
/// first omitted term is below 2e-18.
#[rustfmt::skip]
fn ln_gamma_stirling_rest(z: f64) -> f64 {
    let w = 1f64 / (z * z);
    let mut s = 0f64;
    for &c in LN_GAMMA_STIRLING.iter().rev() {
        s = s * w + c;
    }
    s / z
}

/// z^z e^-z / Gamma(z) for z > 0, without forming z^z or Gamma(z), which
/// overflow long before their ratio does. By Stirling's formula it equals
/// sqrt(z / (2 pi)) exp(-mu(z)), where mu is the remainder of Stirling's
/// series (DLMF 5.11.1, 5.11.3); that form is used for z >= 10. Below,
/// the exponent z ln z - z - ln Gamma(z) is small, and for z < 1/2 the
/// factor 1 / Gamma(z) = z / Gamma(1 + z) is taken out of it so that ln z
/// does not appear twice. Relative error below 5e-15 (4.5e-15 at most on
/// (1/2, 10), 2.4e-16 elsewhere, against mpmath on 3,000 log-uniform points
/// from 1e-8 to 1e3).
#[rustfmt::skip]
pub(crate) fn rgamma_scaled(z: f64) -> f64 {
    if z >= 10f64 {
        (z / (2f64 * PI)).sqrt() * (-ln_gamma_stirling_rest(z)).exp()
    } else if z >= 0.5 {
        (z * z.ln() - z - ln_gamma(z)).exp()
    } else {
        // ln Gamma(1 + z) = ln Gamma(2 + z) - ln(1 + z), as in ln_gamma.
        z * (z * z.ln() - z - (ln_gamma_near_two(z) - z.ln_1p())).exp()
    }
}

/// Calculates the regularized lower incomplete gamma function P(a,x).
///
/// The regularized lower incomplete gamma function is defined as:
///
/// $$ P(a,x) = \frac{\gamma(a,x)}{\Gamma(a)} = \frac{1}{\Gamma(a)} \int_0^x t^{a-1} e^{-t} dt $$
///
/// # Arguments
///
/// * `a` - The shape parameter
/// * `x` - The upper limit of integration
///
/// # Returns
///
/// The value of P(a,x)
///
/// # Panics
///
/// Panics if `x` < 0 or if `a` ≤ 0.
#[rustfmt::skip]
pub fn gammp(a: f64, x: f64) -> f64 {
    assert!(x >= 0f64 && a > 0f64, "Bad args in gammp");

    // Handle edge cases
    if x == 0f64 {
        return 0f64;
    }
    if x == f64::INFINITY {
        return 1f64;
    }

    if use_temme(a, x) {
        // Uniform asymptotic expansion for large a near the mean
        let tail = gamma_temme(a, x);
        if x < a {
            tail
        } else {
            1f64 - tail
        }
    } else if x < a + 1f64 {
        // Series representation - more accurate for x < a+1
        gser(a, x)
    } else {
        // Continued fraction representation
        1f64 - gcf(a, x)
    }
}

/// Calculates the regularized upper incomplete gamma function Q(a,x).
///
/// The regularized upper incomplete gamma function is defined as:
///
/// $$ Q(a,x) = \frac{\Gamma(a,x)}{\Gamma(a)} = \frac{1}{\Gamma(a)} \int_x^\infty t^{a-1} e^{-t} dt $$
///
/// Note that $Q(a,x) = 1 - P(a,x)$.
///
/// # Arguments
///
/// * `a` - The shape parameter
/// * `x` - The lower limit of integration
///
/// # Returns
///
/// The value of Q(a,x)
///
/// # Panics
///
/// Panics if `x` < 0 or if `a` ≤ 0
#[rustfmt::skip]
pub fn gammq(a: f64, x: f64) -> f64 {
    assert!(x >= 0f64 && a > 0f64, "Bad args in gammq");

    // Handle edge cases
    if x == 0f64 {
        return 1f64;
    }
    if x == f64::INFINITY {
        return 0f64;
    }

    if use_temme(a, x) {
        // Uniform asymptotic expansion for large a near the mean
        let tail = gamma_temme(a, x);
        if x < a {
            1f64 - tail
        } else {
            tail
        }
    } else if x < a + 1f64 {
        // Series representation
        1f64 - gser(a, x)
    } else {
        // Continued fraction representation - more accurate for x >= a+1
        gcf(a, x)
    }
}

/// Series expansion: P(a, x) = x^a e^-x / Gamma(a) sum_n x^n / (a (a + 1) ... (a + n))
#[rustfmt::skip]
fn gser(a: f64, x: f64) -> f64 {
    const MAXIT: usize = 10_000;
    let mut ap = a;
    let mut del = 1f64 / a;
    let mut sum = 1f64 / a;
    for _ in 0..MAXIT {
        ap += 1f64;
        del *= x / ap;
        sum += del;
        if del.abs() < sum.abs() * EPS {
            break;
        }
    }
    sum * gamma_power_terms(a, x)
}

/// Continued Fraction: Q(a, x) = x^a e^-x / Gamma(a) times Legendre's continued fraction
#[rustfmt::skip]
fn gcf(a: f64, x: f64) -> f64 {
    const MAXIT: usize = 10_000;
    let mut b = x + 1f64 - a;
    let mut c = 1f64 / FPMIN;
    let mut d = 1f64 / b;
    let mut h = d;
    let mut an: f64;
    for i in 1..=MAXIT {
        an = -(i as f64) * (i as f64 - a);
        b += 2f64;
        d = an * d + b;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = b + an / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1f64 / d;
        let del = d * c;
        h *= del;
        if (del - 1f64).abs() < EPS {
            break;
        }
    }
    h * gamma_power_terms(a, x)
}

/// x^a e^-x / Gamma(a) for a > 0 and 0 < x < infinity.
///
/// Forming it as exp(a ln x - x - ln_gamma(a)) rounds terms that can be far
/// larger than their sum (about 2e9 at a = 1e8), and the exponential turns
/// that absolute error into a relative one. With d = x - a the value equals
///
/// R(a) exp(-a g(d / a)),
///
/// where R(a) = a^a e^-a / Gamma(a) (see `rgamma_scaled`) and
/// g(t) = t - ln(1 + t) >= 0, so every term is of the size of the result's
/// logarithm. This is the form of DiDonato and Morris, "Computation of the
/// incomplete gamma function ratios and their inverse", ACM TOMS 12 (1986)
/// 377-393 (their RLOG1 = g); a g(d / a) is a eta^2 / 2 of DLMF 8.12.1.
/// No code is copied. d = x - a is exact where the series for g is used
/// (a / 2 <= x <= 2 a, Sterbenz's lemma). Elsewhere a g(d / a) is at least
/// 0.19 |d|, so the rounding of d (half an ulp) is of the size of the
/// rounding of a g itself; there ln(x / a) is formed from x and a, not from
/// 1 + d / a. (x / a rounds to a subnormal number only for x below about
/// 2.2e-308 a, where its relative rounding error grows; such x are not
/// tested.) R(a) enters through its logarithm, so the result does not
/// underflow before it must (R(a) is large for large a).
fn gamma_power_terms(a: f64, x: f64) -> f64 {
    let d = x - a;
    let e = rlog1_scaled(a, d, (x / a).ln());
    (rgamma_scaled(a).ln() - e).exp()
}

/// Whether `gamma_temme` is used: a >= 20 and |x - a| <= 0.4 a, close to
/// the choice Boost.Math makes for this expansion in double precision. Near
/// the mean the series and the continued fraction need of the order of
/// sqrt(a) terms (billions at a = 1e20); outside this region they converge
/// in fewer than 100.
#[rustfmt::skip]
fn use_temme(a: f64, x: f64) -> bool {
    a >= 20f64 && (x - a).abs() <= 0.4 * a
}

/// The smaller of P(a, x) and Q(a, x) (P for x < a, Q otherwise), for
/// a >= 20 and |x - a| <= 0.4 a, from Temme's uniform asymptotic expansion
/// (Temme, "The asymptotic expansion of the incomplete gamma functions",
/// SIAM J. Math. Anal. 10 (1979) 757-766; DLMF 8.12.3, 8.12.4 and 8.12.8 to
/// 8.12.10):
///
/// Q(a, x) = erfc(eta sqrt(a / 2)) / 2 + R, P(a, x) = erfc(-eta sqrt(a / 2)) / 2 - R,
/// R = exp(-a eta^2 / 2) / sqrt(2 pi a) sum_k c_k(eta) a^-k,
///
/// where eta^2 / 2 = g((x - a) / a) with g(t) = t - ln(1 + t), and eta has
/// the sign of x - a. The caller forms the other function as 1 minus this
/// one. a eta^2 / 2 is formed from the exact x - a (Sterbenz's lemma, as
/// 0.6 a <= x <= 1.4 a), so no large logarithm is rounded. `TEMME` holds the
/// Taylor coefficients in eta of c_0 to c_11, exact rationals from the
/// recurrence DLMF 8.12.9-8.12.10 (with Stirling's coefficients, DLMF
/// 5.11.3, and the series of (x - a) / a in eta) rounded to double; 12 rows
/// of 19 terms leave a truncation below 1e-17 of R here (|eta| <= 0.471,
/// a >= 20). Only the published formulas are used; no code is copied.
#[rustfmt::skip]
fn gamma_temme(a: f64, x: f64) -> f64 {
    let d = x - a;
    let half_eta2_a = rlog1_near_zero(a, d);
    let eta = (2f64 * half_eta2_a / a).sqrt().copysign(d);
    let mut sum = 0f64;
    for row in TEMME.iter().rev() {
        let mut ck = 0f64;
        for &coef in row.iter().rev() {
            ck = ck * eta + coef;
        }
        sum = sum / a + ck;
    }
    let r = (-half_eta2_a).exp() / (2f64 * PI * a).sqrt() * sum;
    // erfc(y) = exp(-y^2) times a smooth factor, and `erfc` forms y^2 = y * y
    // from the rounded y = sqrt(a eta^2 / 2): the factor exp(y * y - a eta^2 / 2)
    // (an exact difference of close numbers) puts back the exponent itself.
    let y = half_eta2_a.sqrt();
    let half_erfc = 0.5 * erfc(y) * (y * y - half_eta2_a).exp();
    if d < 0f64 {
        half_erfc - r
    } else {
        half_erfc + r
    }
}

/// Calculates the complementary error function.
///
/// The complementary error function is defined as:
///
/// $$ \text{erfc}(x) = 1 - \text{erf}(x) = \frac{2}{\sqrt{\pi}} \int_x^\infty e^{-t^2} dt $$
///
/// # Arguments
///
/// * `x` - The input value
///
/// # Returns
///
/// The value of the complementary error function at `x`
#[rustfmt::skip]
pub fn erfc(x: f64) -> f64 {
    if x >= 0f64 {
        erfccheb(x)
    } else {
        2f64 - erfccheb(-x)
    }
}

/// Chebyshev coefficients
///
/// # Panics
///
/// Panics if `z` < 0.
#[rustfmt::skip]
fn erfccheb(z: f64) -> f64 {
    let mut d = 0f64;
    let mut dd = 0f64;

    assert!(z >= 0f64, "erfccheb requires nonnegative argument");
    let t = 2f64 / (2f64 + z);
    let ty = 4f64 * t - 2f64;
    for j in (1..NCOEF - 1).rev() {
        let tmp = d;
        d = ty * d - dd + COF[j];
        dd = tmp;
    }
    t * (-z.powi(2) + 0.5 * (COF[0] + ty * d) - dd).exp()
}

#[rustfmt::skip]
const LN_GAMMA_NEAR_TWO: [f64; 28] = [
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
#[rustfmt::skip]
const LN_GAMMA_STIRLING: [f64; 8] = [
    0.08333333333333333,
    -0.002777777777777778,
    0.0007936507936507937,
    -0.0005952380952380953,
    0.0008417508417508417,
    -0.0019175269175269176,
    0.00641025641025641,
    -0.029550653594771242,
];
#[rustfmt::skip]
const LN_GAMMA_STIRLING_CONST: f64 = 0.4189385332046727;
#[rustfmt::skip]
const NCOEF: usize = 28;
#[rustfmt::skip]
const COF: [f64; 28] = [
    -1.3026537197817094,
    6.419_697_923_564_902e-1,
    1.9476473204185836e-2,
    -9.561_514_786_808_63e-3,
    -9.46595344482036e-4,
    3.66839497852761e-4,
    4.2523324806907e-5,
    -2.0278578112534e-5,
    -1.624290004647e-6,
    1.303655835580e-6,
    1.5626441722e-8,
    -8.5238095915e-8,
    6.529054439e-9,
    5.059343495e-9,
    -9.91364156e-10,
    -2.27365122e-10,
    9.6467911e-11,
    2.394038e-12,
    -6.886027e-12,
    8.94487e-13,
    3.13092e-13,
    -1.12708e-13,
    3.81e-16,
    7.106e-15,
    -1.523e-15,
    -9.4e-17,
    1.21e-16,
    -2.8e-17,
];
#[rustfmt::skip]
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
