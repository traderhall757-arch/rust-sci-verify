//! Tails and quantiles of the Γ distribution with rate 1.

use super::terms::{excess, exp_deficit, exp_times, gamma_terms, laplace, Pair, LARGE, SMALL};
use crate::special::internal::gamma_ln1;
use crate::special::try_gamma_inc;

/// *P*(*a*, *z*) over the terms *zᵃ* e⁻*ᶻ* / Γ(*a*) for *z* ≤ *a*.
///
/// With *t* = *z* e⁻*ᵘ* in the integral of *tᵃ*⁻¹ e⁻*ᵗ* from 0 to *z*, it is the
/// integral over *u* > 0 of exp(−(*a* − *z*) *u* − *z* (e⁻*ᵘ* − 1 + *u*)),
/// where no term of the exponent is positive.
fn lower_ratio(a: f64, z: f64) -> f64 {
    let slope = a - z;
    let width = 2.0 / (slope + slope.hypot((2.0 * z).sqrt()));
    laplace(width, |u| slope * u + z * exp_deficit(-u))
}

/// *Q*(*a*, *z*) over the terms, for *z* ≥ *a*: the same with *t* = *z* e*ᵘ*,
/// exp(−(*z* − *a*) *u* − *z* (e*ᵘ* − 1 − *u*)).
fn upper_ratio(a: f64, z: f64) -> f64 {
    let slope = z - a;
    let width = 2.0 / (slope + slope.hypot((2.0 * z).sqrt()));
    laplace(width, |u| slope * u + z * exp_deficit(u))
}

/// The tail as CDFLIB has it, where that keeps its digits: it loses them for
/// large shapes and tiny results, but for those of a tiny shape.
fn cdflib_tail(a: f64, z: f64, upper: bool) -> Option<f64> {
    if a >= LARGE {
        return None;
    }
    if a * z == 0.0 {
        // CDFLIB gives 0 and 1 there. P(a, z) = z^a / Gamma(a + 1) for a small z.
        let ln_p = a * z.ln() - gamma_ln1(a);
        return Some(if upper { -ln_p.exp_m1() } else { ln_p.exp() });
    }
    let (p, q) = try_gamma_inc(a, z).ok()?;
    Some(if upper { q } else { p }).filter(|&value| value > SMALL.min(1e-3 * a))
}

/// The lower or the upper tail at *z* > 0: ln of the terms, and the tail over
/// them, whose inverse is, but for the sign, the derivative of the logarithm of
/// the tail by ln *z*.
fn tail(a: f64, z: f64, upper: bool) -> (Pair, f64) {
    let terms = gamma_terms(a, (z, 0.0));
    let all = || exp_times((-terms.0, -terms.1), 1.0);
    if let Some(value) = cdflib_tail(a, z, upper) {
        return (terms, all() * value);
    }
    let ratio = match (upper, z <= a) {
        // A lower tail of at most 1/2 is solved from below, where z < a.
        (false, _) => lower_ratio(a, z),
        (true, false) => upper_ratio(a, z),
        // The other tail is not much larger next to a quantile.
        (true, true) => all() - lower_ratio(a, z),
    };
    (terms, ratio)
}

/// The lower (*P*) or the upper (*Q*) regularized incomplete Γ function of *z*.
pub(crate) fn gamma_tail(a: f64, z: f64, upper: bool) -> f64 {
    if z <= 0.0 || z == f64::INFINITY {
        return if (z <= 0.0) == upper { 1.0 } else { 0.0 };
    }
    if a > 1e300 {
        // a + z can overflow. The distribution is narrower than the spacing of doubles, so
        // that the tail is the same for a smaller shape.
        return gamma_tail(a * f64::EPSILON, z * f64::EPSILON, upper);
    }
    cdflib_tail(a, z, upper).unwrap_or_else(|| {
        // The smaller tail, or nearly.
        let terms = gamma_terms(a, (z, 0.0));
        let (tail, of_upper) = if z <= a {
            (exp_times(terms, lower_ratio(a, z)), false)
        } else {
            (exp_times(terms, upper_ratio(a, z)), true)
        };
        if upper == of_upper {
            tail
        } else {
            1.0 - tail
        }
    })
}

/// The density of *X* = *z* / *β* at *x*, as ln of the terms at *z* and the factor
/// 1 / *x*; `None` at the ends, and where one of the numbers is next to the end
/// of the range of a double. There the logarithms in the densities do not
/// cancel.
pub(crate) fn gamma_density(a: f64, z: Pair, x: f64) -> Option<(Pair, f64)> {
    let inside = |v: f64| (1e-290..1e300).contains(&v);
    (inside(a) && inside(z.0) && inside(x)).then(|| (gamma_terms(a, z), 1.0 / x))
}

/// From this parameter on a quantile is that of the normal distribution with the same
/// mean and variance. What that leaves out (M. Abramowitz and I. A. Stegun, Handbook of
/// Mathematical Functions, 26.2.49) is below *w*² / *a* < 2e-17 of it for a
/// deviate *w* < 39, while the distribution gets too narrow for doubles.
pub(crate) const NORMAL: f64 = 1e20;

/// The quantile of the standard normal distribution, whose square is twice a Γ
/// variable of shape 1/2.
pub(crate) fn normal_deviate(p: f64, q: f64) -> f64 {
    let both = 2.0 * p.min(q);
    if both >= 1.0 {
        return 0.0;
    }
    let size = (2.0 * gamma_quantile(0.5, 1.0 - both, both)).sqrt();
    size.copysign(p - q)
}

/// The *z* with *P*(*a*, *z*) = *p* and *Q*(*a*, *z*) = *q*, for 0 < *p* < 1
/// and *q* = 1 − *p*, of which the smaller one is taken as exact; 0 where it
/// is below the smallest double.
///
/// Newton's method for the logarithm of the smaller tail as a function of
/// ln *z*. It is concave, because the density of ln *Z* is log-concave, and
/// the starts are bounds of the root, so that the iterates approach it from
/// one side and no bracket is needed.
pub(crate) fn gamma_quantile(a: f64, p: f64, q: f64) -> f64 {
    gamma_quantile_and_ln(a, p, q).0
}

/// [`gamma_quantile`] and its logarithm, which has digits where the quantile
/// underflows.
pub(crate) fn gamma_quantile_and_ln(a: f64, p: f64, q: f64) -> (f64, f64) {
    if a >= NORMAL {
        let z = a + normal_deviate(p, q) * a.sqrt();
        return (z, z.ln());
    }
    let upper = q < p;
    let target = p.min(q);
    let ln_target = target.ln();
    // P(Z > a + sqrt(2 a l) + l) and P(Z < a - sqrt(2 a l)) are at most e^-l
    // (B. Laurent and P. Massart, Ann. Statist. 28 (2000), 1302-1338).
    let deviation = (-2.0 * a * ln_target).sqrt();
    // P(a, z) <= z^a / Gamma(a + 1), nearly equal for a small z.
    let ln_p = if upper { (-q).ln_1p() } else { ln_target };
    let power = if a < 1.0 {
        (ln_p + gamma_ln1(a)) / a
    } else {
        let (terms, _) = gamma_terms(a, (a, 0.0));
        a.ln() - 1.0 + (ln_p + a.ln() - terms) / a
    };
    if power < -700.0 {
        return (power.exp(), power);
    }
    let ln_z = if upper {
        (a + deviation - ln_target).ln()
    } else {
        power.max((a - deviation).max(0.0).ln())
    };
    let mut z = ln_z.exp();
    for _ in 0..100 {
        let (terms, ratio) = tail(a, z, upper);
        let step = excess(terms, ratio, target) * if upper { ratio } else { -ratio };
        z *= step.exp();
        // The next step would be of the order of the square of this one, in
        // units of the width of the distribution; and no step can be finer than a double.
        if step.abs() <= (1e-9 * ratio.min(1.0)).max(1e-15) {
            break;
        }
    }
    (z, z.ln())
}
