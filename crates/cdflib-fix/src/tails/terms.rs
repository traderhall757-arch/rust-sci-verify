//! Logarithms of the terms *zᵃ* e⁻*ᶻ* / Γ(*a*) and *xᵃ* *yᵇ* / Β(*a*, *b*),
//! carried in two doubles.
//!
//! The sums *a* ln *z* − *z* − ln Γ(*a*) and *a* ln *x* + *b* ln *y* −
//! ln Β(*a*, *b*) cancel for large parameters. In the saddle-point form
//! (C. Loader, Fast and Accurate Computation of Binomial Probabilities,
//! 2000) nothing large is left: with *R*(*a*) = *aᵃ* e⁻*ᵃ* / Γ(*a*) and the
//! deviance *D*(*a*, *m*) = *a* ln(*a* / *m*) + *m* − *a*, they are
//! *R*(*a*) exp(−*D*(*a*, *z*)) and, with *c* = *a* + *b*,
//! *R*(*a*) *R*(*b*) / *R*(*c*) · exp(−*D*(*a*, *c* *x*) − *D*(*b*, *c* *y*)).

use std::f64::consts::PI;

/// From this parameter on, and below this result, the tails are not CDFLIB's.
pub(crate) const LARGE: f64 = 1e3;

/// See [`LARGE`].
pub(crate) const SMALL: f64 = 1e-200;

/// A number as an unevaluated sum of two doubles.
pub(crate) type Pair = (f64, f64);

/// *a* + *b* as the rounded sum and its error (Knuth, The Art of Computer
/// Programming, volume 2, 4.2.2, theorem B).
pub(crate) fn two_sum(a: f64, b: f64) -> Pair {
    let s = a + b;
    let part = s - a;
    (s, (a - (s - part)) + (b - part))
}

/// *a* *b* as the rounded product and its error, for a pair *a*.
pub(crate) fn product(a: Pair, b: f64) -> Pair {
    let p = a.0 * b;
    (p, a.0.mul_add(b, -p) + a.1 * b)
}

/// The deviance *D*(*x*, *m*) = *x* ln(*x* / *m*) + *m* − *x*, given *m* and
/// *d* = *m* − *x* as pairs: the series in *v* = *d* / (*m* + *x*) (DLMF
/// 4.6.4) where *v* is small, the formula itself where nothing cancels.
pub(crate) fn deviance(x: f64, m: Pair, d: Pair) -> Pair {
    let (s, s_rest) = two_sum(m.0, x);
    let s_rest = s_rest + m.1;
    let v = d.0 / s;
    if v.abs() < 0.5 {
        let v_rest = ((-v).mul_add(s, d.0) + d.1 - v * s_rest) / s;
        let dv = d.0 * v;
        let dv_rest = d.0.mul_add(v, -dv) + d.0 * v_rest + d.1 * v;
        // ln(x / m) = -2 artanh(v), whose first term gives d v.
        let mut term = 2.0 * x * v;
        let mut sum = 0.0;
        for k in 1..30 {
            term *= v * v;
            sum += term / f64::from(2 * k + 1);
        }
        // The first term of the derivative of the sum by v, which is enough: for large
        // x the terms matter only where v is small.
        let sum_rest = 2.0 * x * v * v * v_rest;
        let (hi, lo) = two_sum(dv, -sum);
        return (hi, lo + dv_rest - sum_rest);
    }
    let ratio = x / m.0;
    let (ln, rest) = if (1e-290..1e290).contains(&ratio) {
        let rest = ((-ratio).mul_add(m.0, x) - ratio * m.1) / x;
        (ratio.ln(), rest)
    } else {
        (x.ln() - m.0.ln(), 0.0)
    };
    let p = x * ln;
    let (hi, lo) = two_sum(p, d.0);
    (hi, lo + x.mul_add(ln, -p) + x * rest + d.1)
}

/// ln *R*(*a*), *R*(*a*) = *aᵃ* e⁻*ᵃ* / Γ(*a*), for *a* > 0: Stirling's
/// series (DLMF 5.11.1) from *a* = 15 on, and the recurrence of Γ below.
fn ln_scale(a: f64) -> f64 {
    if a < 1e-17 {
        // R(a) = a (1 + O(a ln a))
        return a.ln();
    }
    let steps = (16.0 - a).max(0.0).floor();
    let rest: f64 = (0..steps as i32)
        .map(|i| {
            let a = a + f64::from(i);
            (a + 0.5) * (1.0 / a).ln_1p() - 1.0
        })
        .sum();
    let end = a + steps;
    let s = 1.0 / (end * end);
    let series = 1.0 / 12.0
        - s * (1.0 / 360.0 - s * (1.0 / 1260.0 - s * (1.0 / 1680.0 - s * (1.0 / 1188.0))));
    0.5 * (a / (2.0 * PI)).ln() - rest - series / end
}

/// ln(*zᵃ* e⁻*ᶻ* / Γ(*a*)) for *a*, *z* > 0.
pub(crate) fn gamma_terms(a: f64, z: Pair) -> Pair {
    let (d, rest) = two_sum(z.0, -a);
    let (hi, lo) = deviance(a, z, two_sum(d, rest + z.1));
    let (sum, rest) = two_sum(ln_scale(a), -hi);
    two_sum(sum, rest - lo)
}

/// ln(*xᵃ* *yᵇ* / Β(*a*, *b*)) for *a*, *b* > 0 and 0 < *x* < 1,
/// *y* = 1 − *x*, of which the smaller one is taken as exact.
pub(crate) fn beta_terms(a: f64, b: f64, x: f64, y: f64) -> Pair {
    if y < x {
        return beta_terms(b, a, y, x);
    }
    let c = two_sum(a, b);
    // The means c x and c y = c - c x, and their distances from a and b.
    let near = product(c, x);
    let (d, d_rest) = two_sum(near.0, -a);
    let d = two_sum(d, d_rest + near.1);
    let (far, far_rest) = two_sum(c.0, -near.0);
    let far = two_sum(far, far_rest + c.1 - near.1);
    let first = deviance(a, near, d);
    let second = deviance(b, far, (-d.0, -d.1));
    let scale = ln_scale(a) + ln_scale(b) - ln_scale(c.0);
    let (sum, rest) = two_sum(scale, -first.0);
    let (sum, more) = two_sum(sum, -second.0);
    two_sum(sum, rest + more - first.1 - second.1)
}

/// *factor* exp(*ln*), also where the exponential alone would underflow.
pub(crate) fn exp_times(ln: Pair, factor: f64) -> f64 {
    let root = (0.5 * ln.0).exp();
    if root == 0.0 {
        return 0.0;
    }
    root * (factor * (1.0 + ln.1)) * root
}

/// ln(*tail* / *target*) for the tail *ratio* exp(*terms*): by logarithms where one of
/// the two is next to the smallest double.
pub(crate) fn excess(terms: Pair, ratio: f64, target: f64) -> f64 {
    let tail = exp_times(terms, ratio);
    if target > SMALL && tail > SMALL {
        (tail / target).ln()
    } else {
        terms.0 + ratio.ln() - target.ln() + terms.1
    }
}

/// e*ᵛ* − 1 − *v*.
pub(crate) fn exp_deficit(v: f64) -> f64 {
    if v.abs() >= 1.0 {
        return v.exp_m1() - v;
    }
    let (mut term, mut sum) = (v, 0.0);
    for k in 2..20 {
        term *= v / f64::from(k);
        sum += term;
    }
    sum
}

/// *v* − ln(1 + *v*) for *v* ≥ 0.
pub(crate) fn log_deficit(v: f64) -> f64 {
    if v >= 1.0 {
        return v - v.ln_1p();
    }
    // ln(1 + v) = 2 artanh(w) with w = v / (2 + v) (DLMF 4.6.4).
    let w = v / (2.0 + v);
    let mut power = 2.0 * w;
    let mut rest = 0.0;
    for k in 1..18 {
        power *= w * w;
        rest += power / f64::from(2 * k + 1);
    }
    v * w - rest
}

/// The integral of exp(−*exponent*(*u*)) over *u* > 0 for an exponent that is
/// 0 at 0 and convex, with *width* of the size of the *u* where it reaches 1.
///
/// With *u* = *width* exp(*t* − e⁻*ᵗ*) the trapezoidal rule converges
/// exponentially (H. Takahasi and M. Mori, Double Exponential Formulas for
/// Numerical Integration, Publ. RIMS 9 (1974), 721-741).
pub(crate) fn laplace(width: f64, exponent: impl Fn(f64) -> f64) -> f64 {
    const STEP: f64 = 0.1;
    let term = |i: i32| {
        let t = STEP * f64::from(i);
        let decay = (-t).exp();
        let u = width * (t - decay).exp();
        (-exponent(u)).exp() * u * (1.0 + decay)
    };
    let mut sum = term(0);
    for direction in [1, -1] {
        for i in 1..200 {
            let t = term(direction * i);
            sum += t;
            if t <= 1e-18 * sum {
                break;
            }
        }
    }
    STEP * sum
}
