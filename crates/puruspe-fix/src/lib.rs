//! `puruspe::betai` and `puruspe::ln_gamma` from puruspe 0.4.4 with the
//! fixes in `fixes/puruspe/` applied in order
//! (`0001-Fix-betai-for-large-a-and-b.patch`, then
//! `0002-Make-ln_gamma-accurate-for-all-real-arguments.patch`), so the
//! harness can verify them before they are offered upstream. Root causes
//! and evidence: `findings/001-puruspe-betai.md` and
//! `findings/033-puruspe-ln-gamma.md`.
//!
//! **Source and license.** The items below are copied verbatim from puruspe
//! 0.4.4 (<https://github.com/Axect/puruspe>, commit `f3eb94b`) after
//! applying the patches: `betai`, `betacf`, `betaiapprox` and `SWITCH` from
//! `src/beta.rs`; `EPS`, `FPMIN`, `Y` and `W` from `src/lib.rs`;
//! `ln_gamma`, `ln_gamma_near_two` and the `LN_GAMMA_*` coefficients from
//! `src/gamma.rs`. puruspe is MIT OR Apache-2.0, Copyright (c) 2021 Tae Geun
//! Kim; its MIT license text is in `LICENSE-MIT-puruspe`. The `betai`
//! algorithms follow Numerical Recipes, 3rd ed., section 6.4; the patched
//! switch point a / (a + b) is the one Boost.Math's `ibeta_imp` uses for
//! a, b >= 1 (the idea only; no Boost code is copied). The new `ln_gamma`
//! is written from the DLMF formulas named in its documentation (5.5.3,
//! 5.7.3, 5.11.1), with coefficients computed by mpmath; no other
//! implementation is copied. `scripts/check_fixes.py` (CI) checks that the
//! copies equal the patched upstream source, so the code tested here is
//! the code in the patches.
//!
//! **Verified accuracy.** `betai`: relative error against mpmath at most
//! 3.6e-11 on the `betainc` grid, 3.4e-10 on `betainc_large` and 2.8e-10 on
//! `betainc_switch` (reports in `reports/puruspe-fix-0.1.0.md`; CI asserts
//! 5e-11, 4e-10 and 3.5e-10). The random check of 20,000 inputs in finding
//! 001 was made before the `ln_gamma` fix (at most 1.1e-9 where a or
//! b <= 3000, up to 4.8e-6 on results below 1e-115 where both exceed 3000);
//! it is redone for the revised patch in Milestone 5, part 60. The remaining
//! error comes from the prefactor
//! `exp(ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + ...)`, whose
//! exponential magnifies the rounding of its large terms; see finding 001.
//! `ln_gamma`: see its documentation.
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
        return betaiapprox(a, b, x);
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1f64 - x).ln()).exp();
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
    let lnmu = mu.ln();
    let lnmuc = (1f64 - mu).ln();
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
    let mut sum = 0f64;
    for j in 0..18 {
        t = x + (xu - x) * Y[j];
        sum += W[j] * (a1 * (t.ln() - lnmu) + b1 * ((1f64 - t).ln() - lnmuc)).exp();
    }
    let ans = sum
        * (xu - x)
        * (a1 * lnmu - ln_gamma(a) + b1 * lnmuc - ln_gamma(b) + ln_gamma(a + b)).exp();
    if x > mu {
        1f64 - ans
    } else {
        -ans
    }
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
    // 8 terms: for z >= 10 the first omitted term is below 2e-18.
    let w = 1f64 / (z * z);
    let mut s = 0f64;
    for &c in LN_GAMMA_STIRLING.iter().rev() {
        s = s * w + c;
    }
    let s = LN_GAMMA_STIRLING_CONST + s / z;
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

#[cfg(test)]
mod tests {
    //! The coefficient tables of `ln_gamma` against the formulas that define
    //! them. Their last terms change the result by less than an ulp, so the
    //! reference checks alone cannot tell a wrong sign there.
    use super::{LN_GAMMA_NEAR_TWO, LN_GAMMA_STIRLING, LN_GAMMA_STIRLING_CONST};

    fn close(got: f64, want: f64, rel: f64) -> bool {
        (got - want).abs() <= rel * want.abs()
    }

    /// zeta(k) - 1 by direct summation to N - 1 plus the Euler-Maclaurin
    /// tail from N (DLMF 2.10.1), summed from the smallest term up.
    fn zeta_minus_one(k: i32) -> f64 {
        const N: i32 = 100;
        let (kf, nf) = (f64::from(k), f64::from(N));
        let mut s = nf.powi(1 - k) / (kf - 1f64) + 0.5 * nf.powi(-k) + kf * nf.powi(-k - 1) / 12f64
            - kf * (kf + 1f64) * (kf + 2f64) * nf.powi(-k - 3) / 720f64;
        for n in (2..N).rev() {
            s += f64::from(n).powi(-k);
        }
        s
    }

    #[test]
    fn near_two_series_matches_dlmf_5_7_3() {
        // ln Gamma(2 + t) = (1 - gamma) t + sum_{k >= 2} (-1)^k (zeta(k) - 1) t^k / k
        // (DLMF 5.7.3 with ln Gamma(2 + t) = ln(1 + t) + ln Gamma(1 + t)).
        // Euler's constant gamma from DLMF 5.2.3.
        let euler = 0.577_215_664_901_532_9_f64;
        assert!(close(LN_GAMMA_NEAR_TWO[0], 1f64 - euler, 1e-15));
        for (i, &c) in LN_GAMMA_NEAR_TWO.iter().enumerate().skip(1) {
            let k = i32::try_from(i).unwrap() + 1;
            let sign = if k % 2 == 0 { 1f64 } else { -1f64 };
            let want = sign * zeta_minus_one(k) / f64::from(k);
            assert!(close(c, want, 1e-14), "t^{k}: {c} vs {want}");
        }
    }

    #[test]
    fn stirling_series_matches_dlmf_5_11_1() {
        // B_2k / (2k (2k - 1)) with the Bernoulli numbers B_2 .. B_16 (DLMF 24.2).
        let bernoulli: [(f64, f64); 8] = [
            (1f64, 6f64),
            (-1f64, 30f64),
            (1f64, 42f64),
            (-1f64, 30f64),
            (5f64, 66f64),
            (-691f64, 2730f64),
            (7f64, 6f64),
            (-3617f64, 510f64),
        ];
        for (i, (&c, &(num, den))) in LN_GAMMA_STIRLING.iter().zip(&bernoulli).enumerate() {
            let k = f64::from(u8::try_from(i).unwrap()) + 1f64;
            let want = num / (den * 2f64 * k * (2f64 * k - 1f64));
            assert!(close(c, want, f64::EPSILON), "term {k}: {c} vs {want}");
        }
        // ln(2 pi) / 2 - 1/2 (DLMF 5.11.1, constant term).
        let want = 0.5 * (2f64 * core::f64::consts::PI).ln() - 0.5;
        assert!(close(LN_GAMMA_STIRLING_CONST, want, f64::EPSILON));
    }
}
