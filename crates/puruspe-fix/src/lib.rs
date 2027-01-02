//! `puruspe::betai`, `puruspe::ln_gamma`, `puruspe::gammp`, `puruspe::gammq`,
//! `puruspe::invgammp`, `puruspe::invbetai` and `puruspe::erfc` from puruspe
//! 0.4.4 with the fix in
//! `fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch`
//! applied, so the harness can verify it before it is offered upstream.
//! Root causes and evidence: `findings/001-puruspe-betai.md`,
//! `findings/033-puruspe-ln-gamma.md`, `findings/002-puruspe-gammp.md`,
//! `findings/034-puruspe-gammq.md`,
//! `findings/056-puruspe-invgammp.md` and `findings/057-puruspe-invbetai.md`.
//! `erfc` is unchanged upstream code, copied because the new `gammp` and
//! `gammq` call it.
//!
//! **The second patch** (part 133), in
//! `fixes/puruspe/0002-Fix-the-Bessel-functions-erf-dawson-beta-and-Lambert.patch`:
//! - [`Jn`], [`In`], [`Kn`], [`besseljy`] and [`besselik`] (with [`Jnu_Ynu`]
//!   and [`Inu_Knu`] through them): the power series below x = 2 (DLMF 10.2.2,
//!   10.25.2), Hankel's expansions from x = 25 on (DLMF 10.17.3, 10.17.4), and
//!   recurrences that divide by 2^512 where a value passes that (findings 005
//!   to 008, 337 and 338), with a right [`ldexp`] and [`frexp`] (339).
//! - [`erf`] and its inverses [`inverf`] and [`inverfc`]: Maclaurin series
//!   (DLMF 7.6.1, 7.17.3), and the logarithm of erfc for tiny p (058, 059).
//! - [`beta`]: the first patch's prefactor in place of a difference of
//!   `ln_gamma` values (060).
//! - [`dawson`]: Rybicki's method with its weights in the right place and the
//!   step 1/4, and the series DLMF 7.6.3 and 7.12.1; [`faddeeva`] with the
//!   latter next to the axes (061, 062).
//! - [`lambert_w0`], [`lambert_wm1`] and [`lambert_w`]: series next to -1/e
//!   and 0 (DLMF 4.13.5, 4.13.6) in front of the lambert_w crate, and a
//!   complex function of its own (Corless and others 1996) (063, 064, 263).
//!
//! What the patch leaves as it is comes from the release: J_0, J_1, K_0, K_1,
//! `gamma`, `erfcx`, and the Faddeeva function away from the axes.
//!
//! **Source and license.** The items below are copied verbatim from puruspe
//! 0.4.4 (<https://github.com/Axect/puruspe>, commit `f3eb94b`) after
//! applying the patch: `betai`, `betai_pair`, `betai_small_b`, `bgrat`,
//! `beta_series`, `betacf`, `betaiapprox`, `beta_power_terms`,
//! `beta_power_parts`, `sum_and_error`, `rlog1_scaled`, `rlog1_near_zero`,
//! `SWITCH`, `invbetai` and `invbetai_start` from `src/beta.rs`; `EPS`,
//! `FPMIN`, `TINY`, `Y` and `W` from `src/lib.rs`; `ln_gamma`,
//! `ln_gamma_near_two`, `ln_gamma_stirling_rest`, `rgamma_scaled`, the
//! `LN_GAMMA_*` coefficients, `gammp`, `gammq`, `gammq_small_a`, `gser`,
//! `gser_sum`, `gcf`, `gamma_power_terms`, `gamma_power_terms_ln`,
//! `use_temme`, `gamma_temme`, `TEMME`, `invgammp` and `invgammp_start` from
//! `src/gamma.rs`; `erfc`, `erfccheb`, `NCOEF` and `COF` from
//! `src/error.rs`.
//! puruspe is MIT OR Apache-2.0, Copyright (c) 2021 Tae Geun Kim; its MIT
//! license text is in `LICENSE-MIT-puruspe`. The `betai` algorithms follow
//! Numerical Recipes, 3rd ed., section 6.4; the switch point a / (a + b) is
//! the one Boost.Math's `ibeta_imp` uses for a, b >= 1. The prefactor
//! x^a (1 - x)^b / B(a, b) is written from the formulas of DiDonato and
//! Morris, ACM TOMS 18 (1992) 360-373 (BRCOMP and RLOG1), and Temme,
//! Special Functions (1996), section 11.3, with the idea of Boost.Math's
//! `ibeta_power_terms` of forming the bases minus one; Knuth's two-sum
//! (TAOCP vol. 2, 4.2.2) and DLMF 4.37.24, 4.6.1, 5.11.1 and 5.11.3 for the
//! pieces. For a >= 15 with b <= 3000 and x >= 1/2 (or the mirror case),
//! `betai_small_b` forms the smaller tail as a sum of positive terms: the
//! series DLMF 8.17.8 at or above the mean, and below it the recurrence
//! DLMF 8.17.21 (DiDonato and Morris's BUP) on top of their asymptotic
//! expansion BGRAT (same paper, section 9). The new `ln_gamma` is written
//! from the DLMF formulas named in its documentation (5.5.3, 5.7.3,
//! 5.11.1), with coefficients computed by mpmath. `gammp` and `gammq` keep
//! Numerical Recipes' series and continued fraction (3rd ed., section 6.2)
//! for the sums, form the prefactor x^a e^-x / Gamma(a) as
//! R(a) exp(-a g((x - a) / a)) from DiDonato and Morris, ACM TOMS 12 (1986)
//! 377-393, with g(t) = t - ln(1 + t) from the beta prefactor's helpers,
//! use Temme's uniform expansion for a >= 20 and |x - a| <= 0.4 a (SIAM J.
//! Math. Anal. 10 (1979) 757-766; DLMF 8.12.3-8.12.10) with 12 coefficient
//! functions computed as exact rationals from those formulas, and for
//! a < 1/2 and x < a + 1 form Q directly from the series DLMF 8.7.1 with
//! 8.2.1, split as in DiDonato and Morris (1986). `invgammp` and
//! `invbetai` keep upstream's starting guesses (from Numerical Recipes,
//! sections 6.2 and 6.4) and solve, as DiDonato and Morris do in the two
//! papers above, for the smaller of the two tails: Newton's method on its
//! logarithm in ln x, or in ln(x / (1 - x)), with a bracket and bisection.
//! Only ideas and published formulas are used; no Boost, TOMS or other
//! code is copied. `scripts/check_fixes.py` (CI) checks that the copies
//! equal the patched upstream source, so the code tested here is the code
//! in the patch.
//!
//! **Verified accuracy** (relative error against mpmath; reports in
//! `reports/puruspe-fix-0.1.0.md`; every point of every grid passes).
//! `betai`: at most 1.1e-13 on `betainc` (639 points), 3.0e-13 on
//! `betainc_large` (208, out to 30 standard deviations) and 1.7e-14 on
//! `betainc_switch` (186); CI asserts 2e-13, 4e-13 and 2e-14. On 20,000
//! random inputs (finding 001; a and b log-uniform from 0.01 to 1e5) the
//! worst is 3.0e-13 where a or b <= 3000 and 9.5e-14 where both exceed
//! 3000; on 5,000 more with a and b up to 1e8, 1.2e-13 and 8.5e-14; on
//! 9,348 with b from 1e-4 to 1 and a from 15 to 1e7, 2.7e-13; on 340
//! within 5 standard deviations of the mean with non-integer a and b from
//! 3000 to 2e9 (the quadrature branch), 5.8e-14. `ln_gamma`: see its documentation (3.4e-16 on
//! `ln_gamma`; CI asserts 1e-15). `gammp` and `gammq`: at most 7.7e-14 on
//! `gammainc` (192 points), 8.9e-14 on `gammainc_large` (51, a up to 1e8),
//! 1.7e-13 on `gamma_cdf` and 1.6e-13 on `gamma_sf` (538 each); CI asserts
//! 8e-14, 1e-13, 2e-13 and 2e-13. On 6,300 random inputs (finding 002; a
//! log-uniform from 0.01 to 1e8) the worst is 2.8e-13 for P and 3.4e-13
//! for Q; on 3,000 with a from 1e-8 to 1/2 and x < a + 1 (finding 034),
//! Q is within 2.4e-15. `invgammp`: at most 6.6e-14 on `gamma_ppf` (432
//! points, p down to 5e-324); CI asserts 7e-14; on 3,000 random inputs
//! (finding 056) none above 2e-13, worst 1.1e-13. `invbetai`: at most
//! 1.4e-13 on `betaincinv` (1,620 points); CI asserts 2e-13; on 1,894
//! random inputs (finding 057) the worst is 2.7e-14. `erfc`: at most
//! 7.7e-14 on the `erfc` grid, as upstream; CI asserts 8e-14.
//!
//! The second patch: every point of 24 datasets passes. The largest errors are
//! 2.1e-15 for `beta`, 4.9e-16 for `dawson`, 2.1e-16 for `erf`, 4.6e-16 for its
//! inverses, 8.7e-16 for Lambert W, 4.9e-14 for each part of `faddeeva`, and
//! for the Bessel functions 1.2e-14 up to the order 500 and 2.8e-14 up to
//! 2,000, but 5.3e-14 for Y next to a zero and 6.7e-11 for J_0 and J_1 at
//! x = 1e6, which are the release's. The bounds are in
//! `crates/check-puruspe/src/fix.rs`.
//!
//! The copies keep upstream formatting and idioms, hence the `rustfmt::skip`
//! and the allowed lints.

#![allow(
    clippy::excessive_precision,
    clippy::float_cmp,
    clippy::needless_range_loop,
    clippy::unnecessary_min_or_max
)]

mod bessel;
mod dawson;
mod faddeeva;
mod lambert;
mod utils;

use core::f64::consts::FRAC_2_SQRT_PI;
use core::f64::consts::PI;
use puruspe::erfcx;
use utils::polynomial;

pub use bessel::{In, Inu_Knu, Jn, Jnu_Ynu, Kn, besselik, besseljy};
pub use dawson::dawson;
pub use faddeeva::faddeeva;
pub use lambert::{lambert_w, lambert_w0, lambert_wm1, sp_lambert_w0, sp_lambert_wm1};
pub use utils::{frexp, ldexp};

#[rustfmt::skip]
const SWITCH: usize = 3000;

#[rustfmt::skip]
const EPS: f64 = f64::EPSILON;
#[rustfmt::skip]
const FPMIN: f64 = f64::MIN_POSITIVE / EPS;
/// Tail probabilities below this are handled through their logarithms in
/// `invgammp` and `invbetai`, away from the subnormal range.
#[rustfmt::skip]
const TINY: f64 = 1e-290;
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
    betai_pair(a, b, x).0
}

/// I_x(a, b) and 1 - I_x(a, b) for a, b > 0 and 0 <= x <= 1, the larger
/// one formed as 1 minus the smaller, so both have full relative accuracy
/// (`invbetai` needs 1 - I where it is tiny, which 1 - betai(a, b, x)
/// loses, and betai(b, a, 1 - x) loses through the rounding of 1 - x).
#[rustfmt::skip]
fn betai_pair(a: f64, b: f64, x: f64) -> (f64, f64) {
    if x == 0f64 || x == 1f64 {
        return (x, 1f64 - x);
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
    // One parameter at least 15, the other at most 3000, x on the larger
    // one's side of 1/2: the continued fraction converges slowly near the
    // mean and loses up to 1e-10 there to rounding (4e-7 for b near 1e-3),
    // so `betai_small_b` sums positive terms instead.
    let small = if b <= switch && a >= 15f64 && x >= 0.5 {
        betai_small_b(a, b, 1f64 - x, x.ln(), bt)
    } else if a <= switch && b >= 15f64 && x <= 0.5 {
        betai_small_b(b, a, x, (-x).ln_1p(), bt).map(|(j, i)| (i, j))
    } else {
        None
    };
    if let Some(pair) = small {
        return pair;
    }
    if x < a / (a + b) {
        let i = bt * betacf(a, b, x) / a;
        (i, 1f64 - i)
    } else {
        let j = bt * betacf(b, a, 1f64 - x) / b;
        (1f64 - j, j)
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
fn betaiapprox(a: f64, b: f64, x: f64) -> (f64, f64) {
    let a1 = a - 1f64;
    let b1 = b - 1f64;
    let mu = a / (a + b);
    let (c, c_err) = sum_and_error(a, b);
    // The integral runs in e = c t - a, which is 0 at the mean mu = a / c,
    // -a at t = 0 and b at t = 1; its standard deviation is c times that of
    // t. Placing the nodes in e rather than in t avoids rounding t, which
    // next to t = 1 is relatively large in e (1e-9 at a = 1e9).
    let sd = c * (a * b / ((a + b).powi(2) * (a + b + 1f64))).sqrt();
    let ex = x * c_err + x.mul_add(c, -a);
    let eu = if x > a / (a + b) {
        if x >= 1f64 {
            return (1f64, 0f64);
        }
        b.min((10f64 * sd).max(ex + 5f64 * sd))
    } else {
        if x <= 0f64 {
            return (0f64, 1f64);
        }
        (-a).max((-10f64 * sd).min(ex - 5f64 * sd))
    };
    // The integrand t^(a-1) (1-t)^(b-1) / B(a, b) is split as
    // R(a) R(b) / R(c) c^2 / (a b) times
    // exp((a - 1) ln(t / mu) + (b - 1) ln((1 - t) / (1 - mu))). As in
    // beta_power_terms,
    // (a - 1) ln(1 + e / a) + (b - 1) ln(1 - e / b)
    // = e / b - e / a - (a - 1) g(e / a) - (b - 1) g(-e / b),
    // so the large terms a ln(t / mu) and b ln(...) are never rounded. The
    // nodes lie within 10 standard deviations of the mean (betai uses this
    // only for x within 5), so |e / a| and |e / b| are at most
    // 10 sqrt(b / (a c)) < 10 / sqrt(a) < 0.19 for a, b > 3000.
    let mut sum = 0f64;
    for j in 0..18 {
        let e = ex + (eu - ex) * Y[j];
        let ga = rlog1_near_zero(a, e) / a;
        let gb = rlog1_near_zero(b, -e) / b;
        sum += W[j] * (e / b - e / a - a1 * ga - b1 * gb).exp();
    }
    let ans = sum
        * ((eu - ex) / c)
        * (rgamma_scaled(a) * rgamma_scaled(b) / rgamma_scaled(c))
        * (c / a)
        * (c / b);
    if x > mu {
        (1f64 - ans, ans)
    } else {
        (-ans, 1f64 + ans)
    }
}

/// Calculates the inverse of the regularized incomplete beta function.
///
/// This function finds $x$ such that:
///
/// $$ p = I_x(a,b) = \frac{1}{B(a,b)} \int_0^x t^{a-1} (1-t)^{b-1} dt $$
///
/// # Arguments
///
/// * `p` - The probability value (between 0 and 1)
/// * `a` - First shape parameter
/// * `b` - Second shape parameter
///
/// # Returns
///
/// The value of $x$ for which $I_x(a,b) = p$
#[rustfmt::skip]
pub fn invbetai(p: f64, a: f64, b: f64) -> f64 {
    if p <= 0f64 {
        return 0f64;
    } else if p >= 1f64 {
        return 1f64;
    }
    assert!(a > 0f64 && b > 0f64, "Bad a or b in routine invbetai");
    // Below the median the root of ln I(a, b, x) = ln p is sought, above it
    // that of ln(1 - I) = ln q with q = 1 - p (exact for p >= 1/2), so the
    // smaller tail is always matched to full relative accuracy.
    let lower = p < 0.5;
    let target = if lower { p } else { 1f64 - p };
    let ln_target = target.ln();

    let mut x = invbetai_start(p, a, b, lower, ln_target);

    // Newton's method on G(s) = ln I(a, b, x) - ln p (or ln q - ln(1 - I))
    // in s = ln(x / (1 - x)), with x moved by ds along the logistic curve.
    // G is increasing, concave in the lower tail and convex in the upper
    // one, so after at most one step past the root the iterates approach it
    // from one side; steps are bounded and kept inside the bracket [lo, hi]
    // found so far, with a bisection in s when a step would leave it. As in
    // DiDonato and Morris, ACM TOMS 18 (1992) 360-373, the smaller of I and
    // 1 - I is matched; no code is copied.
    const MAXIT: usize = 200;
    const MAX_STEP: f64 = 16f64;
    let mut lo = 0f64;
    let mut hi = 1f64;
    let mut last = f64::INFINITY;
    for _ in 0..MAXIT {
        let (i, j) = betai_pair(a, b, x);
        let t = if lower { i } else { j };
        let (r, e) = beta_power_parts(a, b, x);
        let ln_bpt = r.ln() - e;
        // ln of the tail; where I underflows (x far below the mean) from the
        // continued fraction and the logarithm of its prefactor.
        let ln_t = if lower && t < TINY {
            ln_bpt + (betacf(a, b, x) / a).ln()
        } else {
            t.ln()
        };
        let mut g = if t >= TINY && target >= TINY {
            (t / target).ln()
        } else {
            ln_t - ln_target
        };
        if !lower {
            g = -g;
        }
        if g == 0f64 {
            return x;
        } else if g > 0f64 {
            hi = x;
        } else {
            lo = x;
        }
        // dG/ds = x^a (1 - x)^b / B(a, b) divided by the tail.
        let dg = (ln_bpt - ln_t).exp();
        let mut ds = -g / dg;
        // A NaN step (infinity over infinity) is clamped too.
        if ds.is_nan() || ds.abs() > MAX_STEP {
            ds = if g > 0f64 { -MAX_STEP } else { MAX_STEP };
        }
        let es = ds.exp();
        let mut next = x * es / ((1f64 - x) + x * es);
        if !(next > lo && next < hi) {
            // With no bracket on one side the step can only have
            // underflowed to 0 or rounded to 1: the root rounds to that.
            if lo == 0f64 || hi == 1f64 {
                return next;
            }
            let odds = (lo / (1f64 - lo)).sqrt() * (hi / (1f64 - hi)).sqrt();
            next = odds / (1f64 + odds);
            if !(next > lo && next < hi) {
                return x;
            }
            ds = f64::INFINITY;
        }
        // Converged once a step changes s by less than an ulp, or once the
        // steps stop shrinking at the level of the rounding errors of G.
        if ds.abs() <= EPS || (ds.abs() < 1e-8 && ds.abs() > 0.5 * last) {
            return next;
        }
        last = ds.abs();
        x = next;
    }
    x
}

/// Starting value for `invbetai`, in (0, 1): Numerical Recipes' guesses.
/// For b >= 1, I(a, b, x) <= x^a / (a B(a, b)), so in the lower tail x is
/// at least (p a B(a, b))^(1 / a); for a >= 1 the same holds for 1 - x in
/// the upper tail. For small p these bounds are close to the root, where
/// the guesses can be far off. The start only sets how many steps
/// `invbetai` takes, not the root it finds.
#[rustfmt::skip]
fn invbetai_start(p: f64, a: f64, b: f64, lower: bool, ln_target: f64) -> f64 {
    let mut x = if a >= 1f64 && b >= 1f64 {
        let t = (-2f64 * ln_target).sqrt();
        let mut z = (2.30753 + t * 0.27061) / (1f64 + t * (0.99229 + t * 0.04481)) - t;
        if lower {
            z = -z;
        }
        let al = (z.powi(2) - 3f64) / 6f64;
        let h = 2f64 / (1f64 / (2f64 * a - 1f64) + 1f64 / (2f64 * b - 1f64));
        let w = (z * (al + h).sqrt() / h)
            - (1f64 / (2f64 * b - 1f64) - 1f64 / (2f64 * a - 1f64))
                * (al + 5f64 / 6f64 - 2f64 / (3f64 * h));
        a / (a + b * (2f64 * w).exp())
    } else {
        let lna = (a / (a + b)).ln();
        let lnb = (b / (a + b)).ln();
        let t = (a * lna).exp() / a;
        let u = (b * lnb).exp() / b;
        let w = t + u;
        if p < t / w {
            (a * w * p).powf(1f64 / a)
        } else {
            1f64 - (b * w * (1f64 - p)).powf(1f64 / b)
        }
    };
    let ln_beta = ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b);
    if lower && b >= 1f64 {
        x = x.max(((ln_target + a.ln() + ln_beta) / a).exp());
    } else if !lower && a >= 1f64 {
        x = x.min(1f64 - ((ln_target + b.ln() + ln_beta) / b).exp());
    }
    if x > 0f64 && x < 1f64 {
        x
    } else {
        0.5
    }
}

/// I_x(a, b) and 1 - I_x(a, b) for a >= 15, b <= 3000 and 1/2 <= x < 1,
/// given y = 1 - x, ln x and bt = x^a y^b / B(a, b); None where neither
/// method below applies (far below the mean, where the continued fraction
/// is accurate). The smaller of the two is formed as a sum of positive
/// terms. At or above the mean a / (a + b), 1 - I = I_y(b, a) comes from
/// `beta_series`, whose terms shrink from the start ((a + b) y <= b).
/// Below it, b is split as b0 + n with 0 < b0 <= 1 and n a whole number,
/// and DLMF 8.17.21 gives
///
/// I_x(a, b) = I_x(a, b0) + sum_(k=0)^(n-1) T_k,
/// T_k = x^a y^(b0+k) / ((b0 + k) B(a, b0 + k)),
/// T_(k+1) = T_k y (a + b0 + k) / (b0 + k + 1),
///
/// (DiDonato and Morris, ACM TOMS 18 (1992) 360-373, BUP), with I_x(a, b0)
/// from `bgrat`. Below the mean each ratio is at least about 1, so the sum
/// starts from its largest term, T_(n-1), formed by `beta_power_terms`, and
/// works down; terms too small for a double then underflow harmlessly, and
/// where I_x(a, b0) does too, the sum alone is I.
#[rustfmt::skip]
fn betai_small_b(a: f64, b: f64, y: f64, ln_x: f64, bt: f64) -> Option<(f64, f64)> {
    if y * (a + b) <= b {
        let j = beta_series(b, a, y, bt);
        return Some((1f64 - j, j));
    }
    let n = if b <= 1f64 { 0f64 } else { b.ceil() - 1f64 };
    let b0 = b - n;
    let mut sum = 0f64;
    if n > 0f64 {
        let mut k = n - 1f64;
        let mut term = beta_power_terms(b0 + k, a, y) / (b0 + k);
        loop {
            sum += term;
            if k == 0f64 {
                break;
            }
            k -= 1f64;
            term *= (b0 + k + 1f64) / (y * (a + b0 + k));
        }
    }
    let i = match bgrat(a, b0, ln_x) {
        Some(i0) => i0 + sum,
        None if sum >= 1e-290 => sum,
        None => return None,
    };
    Some((i, 1f64 - i))
}

/// I_x(a, b) for a >= 15 and b <= 1, given ln x for 1/2 <= x < 1, by the
/// asymptotic expansion for large a of DiDonato and Morris, ACM TOMS 18
/// (1992) 360-373, section 9 (their BGRAT; Temme's expansion in the
/// incomplete gamma function). With T = a + (b - 1) / 2 and u = -T ln x,
///
/// I_x(a, b) = Gamma(a + b) / (Gamma(a) T^b) (Q(b, u) + H sum_n p_n J_n),
///
/// where H = u^b e^-u / Gamma(b), p_0 = 1,
/// p_n = (b - 1) / (2n + 1)! + (1 / n) sum_(m=1)^(n-1) (m b - n) p_(n-m) / (2m + 1)!,
/// J_0 = Q(b, u) / H and
/// J_n = ((b + 2n - 2) (b + 2n - 1) J_(n-1) + (u + b + 2n - 1) (ln(x) / 2)^(2n - 2)) / (4 T^2).
/// Each term is a positive multiple of the previous one's size times
/// (ln x)^2 / (4 T^2) or 1 / T^2 at most, so for x >= 1/2 and a >= 15 fewer
/// than 30 terms reach the rounding level. Gamma(a + b) / (Gamma(a) T^b) is
/// R(a) / R(a + b) exp(b ln(1 + (b + 1) / (2 T)) - a g(b / a)) with R from
/// `rgamma_scaled` and g(t) = t - ln(1 + t), every term small. None where
/// H underflows. Only the published formulas are used; no code is copied.
#[rustfmt::skip]
fn bgrat(a: f64, b: f64, ln_x: f64) -> Option<f64> {
    let t = a + (b - 1f64) / 2f64;
    let u = -t * ln_x;
    let h = gamma_power_terms(b, u);
    if h < f64::MIN_POSITIVE {
        return None;
    }
    let q = gammq(b, u);
    let (c, _) = sum_and_error(a, b);
    let ratio = rgamma_scaled(a) / rgamma_scaled(c)
        * (b * ((b + 1f64) / (2f64 * t)).ln_1p() - rlog1_near_zero(a, b)).exp();
    let l2 = (ln_x / 2f64) * (ln_x / 2f64);
    let t4 = 4f64 * t * t;
    // p[n] and (2n + 1)!
    let mut p = [0f64; 30];
    let mut odd_fact = [0f64; 30];
    p[0] = 1f64;
    odd_fact[0] = 1f64;
    let mut j = q / h;
    let mut l2_pow = 1f64;
    let mut sum = 0f64;
    for n in 1..30 {
        let nf = n as f64;
        odd_fact[n] = odd_fact[n - 1] * (2f64 * nf) * (2f64 * nf + 1f64);
        let mut s = 0f64;
        for m in 1..n {
            s += (m as f64 * b - nf) * p[n - m] / odd_fact[m];
        }
        p[n] = s / nf + (b - 1f64) / odd_fact[n];
        let b2 = b + 2f64 * nf - 2f64;
        j = (b2 * (b2 + 1f64) * j + (u + b2 + 1f64) * l2_pow) / t4;
        l2_pow *= l2;
        let term = p[n] * j;
        sum += term;
        if term.abs() <= EPS * (q / h + sum).abs() {
            break;
        }
    }
    Some(ratio * (q + h * sum))
}

/// I_x(a, b) = bt / a sum_n (a + b)_n / (a + 1)_n x^n (DLMF 8.17.8), given
/// bt = x^a (1 - x)^b / B(a, b). All terms are positive, so there is no
/// cancellation; it is used where (a + b) x <= a, so the terms shrink from
/// the start (never more than 18 sqrt(max(a, 1)) terms in 34,000 random
/// trials).
#[rustfmt::skip]
fn beta_series(a: f64, b: f64, x: f64, bt: f64) -> f64 {
    let mut term = 1f64;
    let mut sum = 1f64;
    for n in 0..10_000 {
        let n = n as f64;
        term *= (a + b + n) / (a + 1f64 + n) * x;
        sum += term;
        if term < sum * EPS {
            break;
        }
    }
    bt / a * sum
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
    let (r, e) = beta_power_parts(a, b, x);
    r * (-e).exp()
}

/// The two factors of `beta_power_terms`, R(a) R(b) / R(c) and the exponent
/// e = a g(d / a) + b g(-d / b), so that `invbetai` can form the logarithm
/// ln(R(a) R(b) / R(c)) - e where the value underflows.
#[rustfmt::skip]
fn beta_power_parts(a: f64, b: f64, x: f64) -> (f64, f64) {
    let (c, c_err) = sum_and_error(a, b);
    let d = x.mul_add(c, -a) + x * c_err;
    // ln(1 + d / a) = ln(x c / a) and ln(1 - d / b) = ln((1 - x) c / b), used
    // where those bases are far from 1; 1 - x is within an ulp for x < 1/2.
    // The bases overflow only for subnormal a or b, where n g(t) is then d.
    let e = rlog1_scaled(a, d, (x * c / a).min(f64::MAX).ln())
        + rlog1_scaled(b, -d, ((1f64 - x) * c / b).min(f64::MAX).ln());
    (rgamma_scaled(a) * rgamma_scaled(b) / rgamma_scaled(c), e)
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
/// `fixes/puruspe/0001-Fix-betai-ln_gamma-gammp-gammq-invgammp-and-invbetai.patch`.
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
        if a < 0.5 {
            // 1 - P loses about eps / Q where P is close to 1
            gammq_small_a(a, x)
        } else {
            // Series representation
            1f64 - gser(a, x)
        }
    } else {
        // Continued fraction representation - more accurate for x >= a+1
        gcf(a, x)
    }
}

/// Q(a, x) for 0 < a < 1/2 and 0 < x < a + 1, where P(a, x) can be close to
/// 1 (Q(0.01, 1) = 0.0022), so 1 - P would lose about eps / Q. From the
/// series of P (DLMF 8.7.1 with 8.2.1),
///
/// Q(a, x) = 1 - x^a / Gamma(1 + a) - x^a / Gamma(1 + a) a sum_(n>=1) (-x)^n / (n! (a + n)),
///
/// with 1 - x^a / Gamma(1 + a) = -expm1(a ln x - ln Gamma(1 + a)), both
/// parts of the size of Q (about a E_1(x)); ln Gamma(1 + a) comes from the
/// series in `ln_gamma_near_two`, not from 1 + a, which rounds. DiDonato
/// and Morris, ACM TOMS 12 (1986) 377-393, use the same split for small a.
/// No code is copied.
#[rustfmt::skip]
fn gammq_small_a(a: f64, x: f64) -> f64 {
    let l = a * x.ln() - (ln_gamma_near_two(a) - a.ln_1p());
    let mut term = 1f64;
    let mut sum = 0f64;
    for n in 1..100 {
        let n = n as f64;
        term *= -x / n;
        let t = term / (a + n);
        sum += t;
        if t.abs() < sum.abs() * EPS {
            break;
        }
    }
    -l.exp_m1() - l.exp() * a * sum
}

/// Series expansion: P(a, x) = x^a e^-x / Gamma(a) sum_n x^n / (a (a + 1) ... (a + n))
#[rustfmt::skip]
fn gser(a: f64, x: f64) -> f64 {
    gser_sum(a, x) * gamma_power_terms(a, x)
}

/// The sum of `gser`, sum_n x^n / (a (a + 1) ... (a + n)), without the
/// factor x^a e^-x / Gamma(a), so that `invgammp` can form ln P(a, x) where
/// P(a, x) underflows.
#[rustfmt::skip]
fn gser_sum(a: f64, x: f64) -> f64 {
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
    sum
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
pub(crate) fn gamma_power_terms(a: f64, x: f64) -> f64 {
    gamma_power_terms_ln(a, x).exp()
}

/// The logarithm of `gamma_power_terms`, ln(x^a e^-x / Gamma(a)), formed
/// the same way and finite where the value itself underflows.
#[rustfmt::skip]
fn gamma_power_terms_ln(a: f64, x: f64) -> f64 {
    let d = x - a;
    let e = rlog1_scaled(a, d, (x / a).ln());
    rgamma_scaled(a).ln() - e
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

/// Calculates the inverse of the regularized lower incomplete gamma function.
///
/// This function finds x such that:
///
/// $$ p = P(a,x) = \frac{1}{\Gamma(a)} \int_0^x t^{a-1} e^{-t} dt $$
///
/// # Arguments
///
/// * `p` - The probability value (between 0 and 1)
/// * `a` - The shape parameter
///
/// # Returns
///
/// The value of x for which P(a,x) = p
///
/// # Panics
///
/// Panics if `a` ≤ 0.
#[rustfmt::skip]
pub fn invgammp(p: f64, a: f64) -> f64 {
    assert!(a > 0f64, "a must be positive in invgammp");
    if p >= 1f64 {
        return f64::INFINITY;
    } else if p <= 0f64 {
        return 0f64;
    }
    // Below the median the root of ln P(a, x) = ln p is sought, above it
    // that of ln Q(a, x) = ln q with q = 1 - p (exact for p >= 1/2), so the
    // smaller tail is always matched to full relative accuracy.
    let lower = p < 0.5;
    let target = if lower { p } else { 1f64 - p };
    let ln_target = target.ln();

    let mut x = invgammp_start(p, a, lower, target, ln_target);

    // Newton's method on G(u) = ln P(a, e^u) - ln p (or ln q - ln Q) in
    // u = ln x, with x multiplied by e^du. G is increasing, concave in the
    // lower tail and convex in the upper one, so after at most one step past
    // the root the iterates approach it from one side; steps are bounded
    // and kept inside the bracket [lo, hi] found so far, with a bisection in
    // u when a step would leave it. The solver follows DiDonato and Morris,
    // ACM TOMS 12 (1986) 377-393, in working with the smaller of P and Q;
    // no code is copied.
    const MAXIT: usize = 200;
    const MAX_STEP: f64 = 16f64;
    let mut lo = 0f64;
    let mut hi = f64::INFINITY;
    let mut last = f64::INFINITY;
    for _ in 0..MAXIT {
        let t = if lower { gammp(a, x) } else { gammq(a, x) };
        // ln of the tail; where P underflows (x far below a) from the series
        // without its prefactor, as gser forms it.
        let ln_t = if lower && t < TINY {
            gamma_power_terms_ln(a, x) + gser_sum(a, x).ln()
        } else {
            t.ln()
        };
        let mut g = if t >= TINY && target >= TINY {
            (t / target).ln()
        } else {
            ln_t - ln_target
        };
        if !lower {
            g = -g;
        }
        if g == 0f64 {
            return x;
        } else if g > 0f64 {
            hi = x;
        } else {
            lo = x;
        }
        // dG/du = x^a e^-x / Gamma(a) divided by the tail.
        let dg = (gamma_power_terms_ln(a, x) - ln_t).exp();
        let mut du = -g / dg;
        // A NaN step (infinity over infinity) is clamped too.
        if du.is_nan() || du.abs() > MAX_STEP {
            du = if g > 0f64 { -MAX_STEP } else { MAX_STEP };
        }
        let mut next = x * du.exp();
        if !(next > lo && next < hi) {
            // With no bracket on one side the step can only have
            // underflowed to 0 or overflowed: the root rounds to that.
            if lo == 0f64 || hi == f64::INFINITY {
                return next;
            }
            next = lo.sqrt() * hi.sqrt();
            if !(next > lo && next < hi) {
                return x;
            }
            du = f64::INFINITY;
        }
        // Converged once a step changes x by less than an ulp, or once the
        // steps stop shrinking at the level of the rounding errors of G.
        if du.abs() <= EPS || (du.abs() < 1e-8 && du.abs() > 0.5 * last) {
            return next;
        }
        last = du.abs();
        x = next;
    }
    x
}

/// Starting value for `invgammp`: Numerical Recipes' guesses (Wilson and
/// Hilferty for a > 1), with 1 - (p - t) / (1 - t) written as q / (1 - t).
/// In the lower tail x is at least (p Gamma(a + 1))^(1 / a), because
/// P(a, x) <= x^a / Gamma(a + 1); for small p that bound is close to the
/// root, where the guesses can be far too large. The start only sets how
/// many steps `invgammp` takes, not the root it finds; 0 means the root
/// underflows.
#[rustfmt::skip]
fn invgammp_start(p: f64, a: f64, lower: bool, target: f64, ln_target: f64) -> f64 {
    let x = if a > 1f64 {
        let t = (-2f64 * ln_target).sqrt();
        let mut z = (2.30753 + t * 0.27061) / (1f64 + t * (0.99229 + t * 0.04481)) - t;
        if lower {
            z = -z;
        }
        a * (1f64 - 1f64 / (9f64 * a) - z / (3f64 * a.sqrt())).powi(3)
    } else {
        let t = 1f64 - a * (0.253 + a * 0.12);
        if p < t {
            (p / t).powf(1f64 / a)
        } else {
            1f64 - (target / (1f64 - t)).ln()
        }
    };
    let x = if lower {
        x.max(((ln_target + ln_gamma(a + 1f64)) / a).exp())
    } else {
        x
    };
    // The solver reaches the root from any start in (0, infinity); a guess
    // that underflows to 0 is replaced by 1.
    if x > 0f64 && x < f64::INFINITY {
        x
    } else {
        1f64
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

/// Calculates the beta function.
///
/// The beta function is defined as:
///
/// $$ B(z,w) = \int_0^1 t^{z-1} (1-t)^{w-1} dt $$
///
/// It can also be expressed in terms of gamma functions:
///
/// $$ B(z,w) = \frac{\Gamma(z)\Gamma(w)}{\Gamma(z+w)} $$
///
/// # Arguments
///
/// * `z` - First parameter
/// * `w` - Second parameter
///
/// # Returns
///
/// The value of the beta function $B(z,w)$
///
/// # Panics
///
/// Panics if `z` ≤ 0 or `w` ≤ 0.
#[rustfmt::skip]
pub fn beta(z: f64, w: f64) -> f64 {
    assert!(
        z > 0f64 && w > 0f64,
        "Bad args in beta: z and w must be positive"
    );
    let (p, q) = beta_factors(z.min(w), z.max(w));
    p * q
}

/// B(a, b) for 0 < a <= b as a product of two factors, neither of which underflows where
/// 1 / B(a, b) is finite. With c = a + b,
///
/// B(a, b) = (a / c)^a (b / c)^b / (R(a) R(b) / R(c)), R(z) = z^z e^-z / Gamma(z)
///
/// (`beta_power_terms` at x = a / c), where no large terms cancel. The power magnifies the
/// rounding error of w = a / c by a, so it is put back: (a / c)^a = w^a exp(a - w c) up to
/// the square of that error, with a - w c from a fused multiply-add and the rounding error
/// of c.
#[rustfmt::skip]
fn beta_factors(a: f64, b: f64) -> (f64, f64) {
    let (c, c_err) = sum_and_error(a, b);
    if c == f64::INFINITY {
        // Both arguments are above 1e291, or b is infinite.
        return (0f64, 0f64);
    }
    let power = |z: f64| {
        // z / c can underflow to 0, but (z / c)^z is then 1 to rounding.
        let w = (z / c).max(f64::from_bits(1));
        let rest = w.mul_add(-c, z) - w * c_err;
        // The limit only matters where w^z is 0 (0 times infinity is NaN).
        w.powf(z) * rest.min(700f64).exp()
    };
    // R(b) / R(c) first: for tiny a and b, R(a) R(b) alone could underflow.
    let scale = rgamma_scaled(a) * (rgamma_scaled(b) / rgamma_scaled(c));
    (power(a) / scale, power(b))
}

/// Calculates the error function.
///
/// The error function is defined as:
///
/// $$ \text{erf}(x) = \frac{2}{\sqrt{\pi}} \int_0^x e^{-t^2} dt $$
///
/// # Arguments
///
/// * `x` - The input value
///
/// # Returns
///
/// The value of the error function at `x`
#[rustfmt::skip]
pub fn erf(x: f64) -> f64 {
    if x.abs() <= 0.5 {
        // The Maclaurin series (DLMF 7.6.1): 1 - erfc(x) has lost the digits of a small x
        return x * polynomial(x * x, ERF_MACLAURIN);
    }
    if x >= 0f64 {
        1.0 - erfccheb(x)
    } else {
        erfccheb(-x) - 1f64
    }
}

/// Calculates the inverse of the complementary error function.
///
/// This function finds x such that:
///
/// $$ p = \text{erfc}(x) = 1 - \text{erf}(x) = \frac{2}{\sqrt{\pi}} \int_x^\infty e^{-t^2} dt $$
///
/// # Arguments
///
/// * `p` - The probability value (between 0 and 2)
///
/// # Returns
///
/// The value of $x$ for which $\text{erfc}(x) = p$: $\infty$ for $p \le 0$ and $-\infty$ for $p \ge 2$
#[rustfmt::skip]
pub fn inverfc(p: f64) -> f64 {
    if p >= 2f64 {
        return f64::NEG_INFINITY;
    } else if p <= 0f64 {
        return f64::INFINITY;
    } else if p > 1f64 {
        return -inverfc(2f64 - p);
    } else if p >= 0.5 {
        // 1 - p is exact
        return inverf_center(1f64 - p);
    } else if p <= FPMIN {
        return inverfc_tail(p);
    }

    let t = (-2f64 * (p / 2f64).ln()).sqrt();
    let mut x = -std::f64::consts::FRAC_1_SQRT_2
        * ((2.30753 + t * 0.27061) / (1f64 + t * (0.99229 + t * 0.04481)) - t);
    for _j in 0..2 {
        let err = erfc(x) - p;
        x += err / (std::f64::consts::FRAC_2_SQRT_PI * (-x.powi(2)).exp() - x * err);
    }
    x
}

/// `inverfc` for the smallest p, where erfc(x) has few digits or none: Newton's method on
/// the logarithm of erfc(x) = exp(-x^2) erfcx(x). It is concave, and sqrt(-ln p) is close
/// enough that the error is below 1e-20 after three steps.
#[rustfmt::skip]
fn inverfc_tail(p: f64) -> f64 {
    let ln_p = p.ln();
    let mut x = (-ln_p).sqrt();
    for _ in 0..3 {
        let scaled = erfcx(x);
        x += (scaled.ln() - x * x - ln_p) * scaled / FRAC_2_SQRT_PI;
    }
    x
}

/// Calculates the inverse of the error function.
///
/// This function finds x such that:
///
/// $$ p = \text{erf}(x) = \frac{2}{\sqrt{\pi}} \int_0^x e^{-t^2} dt $$
///
/// # Arguments
///
/// * `p` - The probability value (between -1 and 1)
///
/// # Returns
///
/// The value of $x$ for which $\text{erf}(x) = p$: infinite for $p = \pm 1$ and beyond
#[rustfmt::skip]
pub fn inverf(p: f64) -> f64 {
    if p <= -0.5 {
        return -inverfc(1f64 + p);
    } else if p >= 0.5 {
        return inverfc(1f64 - p);
    }
    inverf_center(p)
}

/// `inverf` for p from -1/2 to 1/2: Halley's method on erf(x) = p from the first term of the
/// Maclaurin series (DLMF 7.17.3), which is within 6%. Each step cubes the error.
#[rustfmt::skip]
fn inverf_center(p: f64) -> f64 {
    let mut x = p / FRAC_2_SQRT_PI;
    for _ in 0..3 {
        let err = p - erf(x);
        x += err / (FRAC_2_SQRT_PI * (-x * x).exp() - x * err);
    }
    x
}

/// 2 (-1)^k / (sqrt(pi) k! (2k + 1)) for k = 12 to 0
#[rustfmt::skip]
const ERF_MACLAURIN: [f64; 13] = [
    9.422759064650411e-11,
    -1.2290555301717928e-9,
    1.4807192815879218e-8,
    -1.6365844691234924e-7,
    1.6462114365889248e-6,
    -1.492565035840625e-5,
    0.00012055332981789664,
    -0.0008548327023450853,
    0.005223977625442188,
    -0.026866170645131252,
    0.11283791670955126,
    -0.37612638903183754,
    FRAC_2_SQRT_PI,
];

#[rustfmt::skip]
const INV_SQRT_PI: f64 = 0.564_189_583_547_756_3;
