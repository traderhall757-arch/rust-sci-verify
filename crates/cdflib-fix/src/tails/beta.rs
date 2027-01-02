//! Tails and quantiles of the Β distribution.

use super::gamma::{gamma_quantile_and_ln, gamma_tail, normal_deviate, NORMAL};
use super::terms::{
    beta_terms, excess, exp_deficit, exp_times, laplace, log_deficit, two_sum, Pair, LARGE, SMALL,
};
use crate::special::{beta_inc, psi};

/// *a* − (*a* + *b*) *x*, from the smaller one of *x* and *y*: how far *x* lies
/// below the mean.
fn below_mean(a: f64, b: f64, x: f64, y: f64) -> f64 {
    let (c, rest) = two_sum(a, b);
    if x <= y {
        -(x.mul_add(c, -a) + x * rest)
    } else {
        y.mul_add(c, -b) + y * rest
    }
}

/// *I*ₓ(*a*, *b*) over the terms *xᵃ* *yᵇ* / Β(*a*, *b*), for *x* up to the mean,
/// given *below* = *a* − (*a* + *b*) *x*.
///
/// With *t* = *x* e⁻*ᵘ* in the integral of *tᵃ*⁻¹ (1 − *t*)*ᵇ*⁻¹ it is 1 / *y* times the
/// integral over *u* > 0 of exp(−*a* *u*) (1 + *r*)*ᵇ*⁻¹, *r* = (*x* / *y*) (1 − e⁻*ᵘ*). For
/// *b* ≥ 1 the exponent is written as −((*below* + *x*) / *y*) *u* − (*b* − 1) ((*x* / *y*)
/// (e⁻*ᵘ* − 1 + *u*) + *r* − ln(1 + *r*)), where no term is positive, so that nothing
/// cancels for large parameters.
fn lower_ratio(a: f64, b: f64, x: f64, y: f64, below: f64) -> f64 {
    let (odds, excess) = (x / y, b - 1.0);
    let rise = |u: f64| -odds * (-u).exp_m1();
    let integral = if excess >= 0.0 {
        let slope = (below + x) / y;
        let width = 2.0 / (slope + slope.hypot((2.0 * excess * odds / y).sqrt()));
        laplace(width, |u| {
            slope * u + excess * (odds * exp_deficit(-u) + log_deficit(rise(u)))
        })
    } else {
        laplace(1.0 / a, |u| a * u - excess * rise(u).ln_1p())
    };
    integral / y
}

/// Whether CDFLIB's `beta_inc` keeps its digits: it loses them for large parameters
/// and tiny results, but for those of a tiny parameter. So does the integral where its
/// integrand has two scales, as it can for a parameter below 1.
fn cdflib_has_digits(a: f64, b: f64, tail: f64) -> bool {
    let least = a.min(b);
    (a.max(b) < LARGE || least < 1.0) && tail > SMALL.min(1e-3 * least)
}

/// The lower tail as CDFLIB has it, where that keeps its digits.
fn cdflib_tail(a: f64, b: f64, x: f64, y: f64) -> Option<f64> {
    if !cdflib_has_digits(a, b, 1.0) {
        return None;
    }
    Some(beta_inc(a, b, x, y).0).filter(|&tail| cdflib_has_digits(a, b, tail))
}

/// The lower tail at (*x*, *y*): ln of the terms, and the tail over them, whose
/// inverse is the derivative of the logarithm of the tail by ln(*x* / *y*).
fn lower_tail(a: f64, b: f64, x: f64, y: f64) -> (Pair, f64) {
    let terms = beta_terms(a, b, x, y);
    let all = || exp_times((-terms.0, -terms.1), 1.0);
    if let Some(value) = cdflib_tail(a, b, x, y) {
        return (terms, all() * value);
    }
    let below = below_mean(a, b, x, y);
    let ratio = if below >= 0.0 {
        lower_ratio(a, b, x, y, below)
    } else {
        all() - lower_ratio(b, a, y, x, -below)
    };
    (terms, ratio)
}

/// *I*ₓ(*a*, *b*) and its complement for *a*, *b* > 0 and *y* = 1 − *x*, given as
/// CDFLIB has them: the same, but where it loses digits.
pub(crate) fn beta_tails(a: f64, b: f64, x: f64, y: f64, known: Pair) -> Pair {
    let (cum, ccum) = known;
    // Above 1e300 the sums below overflow, and CDFLIB's 0 and 1 are right.
    let inside = x > 0.0 && y > 0.0 && a.max(b) < 1e300;
    if !inside || cdflib_has_digits(a, b, cum.min(ccum)) {
        return known;
    }
    let small = |(terms, ratio)| exp_times(terms, ratio).min(1.0);
    if cum <= ccum {
        let tail = small(lower_tail(a, b, x, y));
        (tail, 1.0 - tail)
    } else {
        let tail = small(lower_tail(b, a, y, x));
        (1.0 - tail, tail)
    }
}

/// ln(*I*ₓ(*a*, *b*) / *target*), also where the two are next to the smallest double.
pub(crate) fn beta_excess(a: f64, b: f64, x: f64, y: f64, target: f64) -> f64 {
    if x <= 0.0 || y <= 0.0 {
        return if x <= 0.0 {
            f64::NEG_INFINITY
        } else {
            -target.ln()
        };
    }
    let (terms, ratio) = lower_tail(a, b, x, y);
    excess(terms, ratio, target)
}

/// The density at *x*, as ln of the terms and the factor 1 / (*x* *y*);
/// `None` at the ends and next to 0. There the logarithms in the densities
/// do not cancel.
pub(crate) fn beta_density(a: f64, b: f64, x: f64, y: f64) -> Option<(Pair, f64)> {
    let (least, most) = (a.min(b), a.max(b));
    let inside = least.min(x).min(most * x) >= 1e-290 && most < 1e290 && y > 0.0;
    inside.then(|| (beta_terms(a, b, x, y), 1.0 / x / y))
}

/// ln(*a* Β(*a*, *b*)).
fn ln_a_beta(a: f64, b: f64) -> f64 {
    if a < 1e-8 {
        // ln(1 + a / b) + ln(Gamma(1 + a) Gamma(1 + b) / Gamma(1 + a + b)), to the first
        // order in a; psi(1) is Euler's constant with a minus sign.
        return (a / b).ln_1p() + a * (psi(1.0) - psi(1.0 + b));
    }
    // From the terms at the mean, which are of its size.
    let c = a + b;
    let (x, y) = (a / c, b / c);
    let ln_y = if x <= y { (-x).ln_1p() } else { y.ln() };
    a.ln() + a * x.ln() + b * ln_y - beta_terms(a, b, x, y).0
}

/// *I*ₓ(*a*, *b*) = *xᵃ* / (*a* Β(*a*, *b*)) for an *x* so small that *b* *x* is
/// negligible, given ln *x*, and its complement.
pub(crate) fn beta_tail_near_zero(a: f64, b: f64, ln_x: f64) -> Pair {
    if b > HUGE {
        // b x can be of any size, and b times the variable is a Γ variable.
        let z = (b.ln() + ln_x).exp();
        return (gamma_tail(a, z, false), gamma_tail(a, z, true));
    }
    let ln = a * ln_x - ln_a_beta(a, b);
    (ln.exp(), -ln.exp_m1())
}

/// A quantile *x* with *y* = 1 − *x* and ln(*x* / *y*), which has digits where *x*
/// or *y* underflows.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Quantile {
    pub(crate) x: f64,
    pub(crate) y: f64,
    log_odds: f64,
}

impl Quantile {
    /// The point whose odds are a Γ quantile of this shape over *large*, which makes
    /// them so small that *y* is 1.
    fn of_gamma(shape: f64, large: f64, p: f64, q: f64) -> Self {
        let (z, ln_z) = gamma_quantile_and_ln(shape, p, q);
        Quantile {
            x: z / large,
            y: 1.0,
            log_odds: ln_z - large.ln(),
        }
    }

    /// The point with this ln(*x* / *y*), or the last one where both are numbers.
    fn at(log_odds: f64) -> Self {
        let log_odds = log_odds.clamp(-700.0, 700.0);
        Quantile {
            x: 1.0 / (1.0 + (-log_odds).exp()),
            y: 1.0 / (1.0 + log_odds.exp()),
            log_odds,
        }
    }

    /// The same point seen from the other end.
    fn mirrored(self) -> Self {
        Quantile {
            x: self.y,
            y: self.x,
            log_odds: -self.log_odds,
        }
    }

    /// The point whose ln(*x* / *y*) is larger by *step*. *x* and *y* keep their
    /// relative accuracy, however small they are.
    fn moved(self, step: f64) -> Self {
        if step.abs() > 600.0 {
            // From one end to the other: the factor below can be 0.
            return Self::at(self.log_odds + step);
        }
        let x = self.x * step.min(0.0).exp();
        let y = self.y * (-step.max(0.0)).exp();
        Quantile {
            x: x / (x + y),
            y: y / (x + y),
            log_odds: self.log_odds + step,
        }
    }

    /// (*factor* *x* / *y*)*ᵖᵒʷᵉʳ*, also where *x* / *y* leaves the range of a double.
    pub(crate) fn odds(self, factor: f64, power: f64) -> f64 {
        if self.x.min(self.y) >= 1e-290 {
            (factor * (self.x / self.y)).powf(power)
        } else if self.log_odds.is_infinite() {
            self.log_odds.exp()
        } else {
            (power * (self.log_odds + factor.ln())).exp()
        }
    }
}

/// A parameter next to which every one below [`NORMAL`] is negligible.
const HUGE: f64 = 1e40;

/// The point with *I*ₓ(*a*, *b*) = *p*, for 0 < *p* < 1 and *q* = 1 − *p*, of which
/// the smaller one is taken as exact.
pub(crate) fn beta_quantile(a: f64, b: f64, p: f64, q: f64) -> Quantile {
    if a.min(b) >= NORMAL {
        // ln(x / y) is normal then, like ln Z for a large Γ shape.
        let mean = Quantile {
            x: 1.0 / (1.0 + b / a),
            y: 1.0 / (1.0 + a / b),
            log_odds: a.ln() - b.ln(),
        };
        return mean.moved(normal_deviate(p, q) * (1.0 / a + 1.0 / b).sqrt());
    }
    if a.max(b) > HUGE {
        // The odds of the side with the smaller parameter are a Γ variable of that
        // shape, divided by the larger one.
        return if a < b {
            Quantile::of_gamma(a, b, p, q)
        } else {
            Quantile::of_gamma(b, a, q, p).mirrored()
        };
    }
    // Both p and q in logarithms, from the smaller one.
    let (ln_p, ln_q) = if p <= q {
        (p.ln(), (-p).ln_1p())
    } else {
        ((-q).ln_1p(), q.ln())
    };
    if let Some(point) = near_zero(a, b, ln_p) {
        return point;
    }
    if let Some(point) = near_zero(b, a, ln_q) {
        return point.mirrored();
    }
    if p <= q {
        lower_quantile(a, b, p)
    } else {
        lower_quantile(b, a, q).mirrored()
    }
}

/// [`beta_quantile`] where it is so small that only the first power of its series
/// counts: for *b* up to [`HUGE`], *b* *x* is negligible.
fn near_zero(a: f64, b: f64, ln_p: f64) -> Option<Quantile> {
    // The quantile of x^a / (a B(a, b)).
    let ln_x = (ln_p + ln_a_beta(a, b)) / a;
    (ln_x < -700.0).then(|| Quantile {
        x: ln_x.exp(),
        y: 1.0,
        log_odds: ln_x,
    })
}

/// [`beta_quantile`] for *p* ≤ 1/2: Newton's method for ln *I*ₓ(*a*, *b*) as a
/// function of *s* = ln(*x* / *y*). It is concave, because the density of *s* is
/// log-concave, so that after one step the iterates approach the root from
/// below, from every start, and no bracket is needed.
fn lower_quantile(a: f64, b: f64, p: f64) -> Quantile {
    // From the mean.
    let mut point = Quantile::at((a / b).ln());
    for _ in 0..200 {
        let (terms, ratio) = lower_tail(a, b, point.x, point.y);
        let step = -excess(terms, ratio, p) * ratio;
        point = point.moved(step);
        // The next step would be of the order of the square of this one, in
        // units of the width of the distribution; and no step can be finer than a double.
        if step.abs() <= (1e-9 * ratio.min(1.0)).max(1e-15) {
            break;
        }
    }
    point
}
