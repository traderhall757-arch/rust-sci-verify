//! The upper tail of the studentized range distribution, the p-value of Tukey's test.

use scirs2_core::numeric::erf::norm_cdf;
use scirs2_core::numeric::gammainc::gamma_prefix;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_2_SQRT_PI};

/// The sum of `term(i)` over the whole numbers `i`, for terms that rise to one peak and fall off on
/// both sides of it: from 0 outwards until they are negligible, or to `reach` if none is.
#[rustfmt::skip]
fn sum_outwards(reach: f64, term: impl Fn(f64) -> f64) -> f64 {
    let last = reach as i32;
    let mut sum = term(0.0);
    let mut negligible = |i: i32| {
        let t = term(f64::from(i));
        sum += t;
        t <= 1e-18 * sum
    };
    // `any` stops at the first negligible term.
    (1..last).any(&mut negligible);
    (-last..0).rev().any(&mut negligible);
    sum
}

/// `P(W > w)` for the range `W` of `k` standard normal values:
///
/// `k * integral of phi(z) (Phi(z)^(k-1) - (Phi(z) - Phi(z-w))^(k-1)) dz`,
///
/// where `z` stands for the largest value. The difference of the powers is taken as the product of
/// `Phi(z-w)` and a sum of positive terms, so a small tail keeps its digits. The trapezoidal
/// rule with step `h` has an error of about `exp(-2 pi^2 / (k h^2))` for this integrand,
/// which is below 1e-17 for `h = 0.7 / sqrt(k)`.
#[rustfmt::skip]
fn range_upper_tail(w: f64, k: usize) -> f64 {
    let groups = k as f64;
    let step = 0.7 / groups.sqrt();
    // The normal density is negligible long before z is 20 away from w / 2.
    let sum = sum_outwards(20.0 / step, |i| {
        let z = 0.5 * w + step * i;
        let (below, beyond) = (norm_cdf(z), norm_cdf(z - w));
        let inside = below - beyond;
        let (mut powers, mut power) = (1.0, 1.0);
        for _ in 2..k {
            power *= below;
            powers = powers * inside + power;
        }
        (-0.5 * z * z).exp() * beyond * powers
    });
    // 1 / sqrt(2 pi)
    groups * step * sum * (0.5 * FRAC_2_SQRT_PI * FRAC_1_SQRT_2)
}

/// `P(Q > q)` for the studentized range `Q` of `k >= 2` groups: the range of `k` standard normal
/// values divided by an independent `S = sqrt(chi^2 / df)` with `df >= 1` degrees of freedom.
///
/// The integral of `P(W > q s)` times the density of `S` is taken over `u = ln s`, where the density is
/// `2 a^a s^(2a) exp(-a s^2) / Gamma(a)` with `a = df / 2`, by the trapezoidal rule, starting next to the
/// peak of the integrand. Both rules converge faster than any power of the step. The result has 12 digits or
/// more in tails of every size.
#[rustfmt::skip]
pub(super) fn upper_tail(q: f64, k: usize, df: f64) -> f64 {
    if q.is_nan() {
        return f64::NAN;
    }
    if q <= 0.0 {
        return 1.0;
    }
    if q == f64::INFINITY {
        return 0.0;
    }
    if q > 1e100 {
        // Here the tail is a power of q, to far more digits than a double has.
        return upper_tail(1e100, k, df) * (1e100 / q).powf(df);
    }
    let a = 0.5 * df;
    let step = (0.4 / (df + k as f64).sqrt()).min(0.1);
    let peak = -0.5 * (0.5 * q * q / df).ln_1p();
    // Below the peak the terms fall as exp(df u), above it and for large df faster.
    let sum = sum_outwards(45.0 / (step * df.sqrt()), |i| {
        let s = (peak + step * i).exp();
        gamma_prefix(a, a * s * s) * range_upper_tail(q * s, k)
    });
    (2.0 * step * sum).min(1.0)
}
