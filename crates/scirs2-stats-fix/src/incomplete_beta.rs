//! `scirs2_stats`'s new module for the regularized incomplete beta function: its density, tails and quantiles.

use scirs2_core::numeric::gammainc::{gamma_prefix, ln_gamma_prefix, standard_density};

/// The arguments `c x` and `c y`, `c = a + b`, of the identities
///
/// `x^a y^b / B(a, b) = G(a, c x) G(b, c y) / G(c, c)` and
/// `x^(a-1) y^(b-1) / B(a, b) = c D(a, c x) D(b, c y) / D(c, c)`
///
/// with `G(a, z) = z^a e^-z / Gamma(a)` and the gamma density `D(a, z) = G(a, z) / z`: the
/// powers of `c` and the exponentials cancel. scirs2-core forms `G` from a logarithm in twice the working
/// precision. `G(a, z)` multiplies a relative error of `z` by `a - z`, so the effect of the
/// rounding errors of `c x`, `c y`, and of the larger one of `x` and `y`, is put back. The square of that effect
/// is not: next to the mean it costs a part in 1e11 for two shapes of 1e18 and all digits for two of 1e30. One
/// large shape alone costs nothing.
#[rustfmt::skip]
struct Arguments {
    x: f64,
    y: f64,
    /// The relative change of the product that the rounding errors have cost.
    correction: f64,
}

#[rustfmt::skip]
impl Arguments {
    /// For `a, b > 0` and `0 < x < 1`, `y = 1 - x`; `None` where the product is below the smallest double.
    fn new(a: f64, b: f64, x: f64, y: f64) -> Option<Self> {
        let c = a + b;
        let (x_rest, y_rest) = if x <= y {
            (0.0, (1.0 - y) - x)
        } else {
            ((1.0 - x) - y, 0.0)
        };
        let argument = |shape: f64, v: f64, rest: f64| {
            let z = c * v;
            let error = c.mul_add(v, -z) + c * rest;
            (z, error / z * (shape - z))
        };
        let (zx, x_change) = argument(a, x, x_rest);
        let (zy, y_change) = argument(b, y, y_rest);
        // scirs2-core takes the logarithm of the quotient for shapes of 10 and more.
        let vanishes = |shape: f64, z: f64| z / shape == 0.0 && shape >= 10.0;
        (!vanishes(a, zx) && !vanishes(b, zy)).then_some(Arguments {
            x: zx,
            y: zy,
            correction: x_change + y_change,
        })
    }
}

/// `x^a y^b / B(a, b)` and its logarithm for `a, b > 0` and `0 < x < 1`, `y = 1 - x`. The value can
/// underflow where the logarithm does not.
#[rustfmt::skip]
fn power_terms(a: f64, b: f64, x: f64, y: f64) -> (f64, f64) {
    let Some(z) = Arguments::new(a, b, x, y) else {
        return (0.0, f64::NEG_INFINITY);
    };
    let c = a + b;
    let value = gamma_prefix(a, z.x) / gamma_prefix(c, c) * gamma_prefix(b, z.y);
    let ln = ln_gamma_prefix(a, z.x) + ln_gamma_prefix(b, z.y) - ln_gamma_prefix(c, c);
    (value * (1.0 + z.correction), ln + z.correction)
}

/// Below `SMALL` the density and the tail are taken at `x * LIFT`, where all products are normal numbers. They are
/// pure powers of `x` there for `b` up to `LARGE`; for larger `b` they depend on `b x` alone, up to a
/// factor `b` in the density, so `b` is divided by `LIFT`.
#[rustfmt::skip]
const SMALL: f64 = 1e-290;

/// See [`SMALL`].
#[rustfmt::skip]
const LARGE: f64 = 1e150;

/// 2^200
#[rustfmt::skip]
const LIFT: f64 = 1.6069380442589903e60;

/// The density `x^(a-1) y^(b-1) / B(a, b)` for `a, b > 0` and `0 <= x <= 1`, `y = 1 - x`.
#[rustfmt::skip]
pub(crate) fn density(a: f64, b: f64, x: f64, y: f64) -> f64 {
    // At an end the power of 0 decides: infinite, 1 or 0.
    let at_end = |near: f64, far: f64| {
        if near < 1.0 {
            f64::INFINITY
        } else if near == 1.0 {
            far
        } else {
            0.0
        }
    };
    if x == 0.0 {
        return at_end(a, b);
    }
    if y == 0.0 {
        return at_end(b, a);
    }
    if x <= SMALL {
        return if b <= LARGE {
            density(a, b, x * LIFT, y) * LIFT.powf(1.0 - a)
        } else {
            density(a, b / LIFT, x * LIFT, y) * LIFT
        };
    }
    let Some(z) = Arguments::new(a, b, x, y) else {
        return 0.0;
    };
    let c = a + b;
    let (near, far) = (standard_density(a, z.x), standard_density(b, z.y));
    if near.min(far) <= SMALL {
        // One factor may have lost its digits where the density has not.
        return (power_terms(a, b, x, y).1 - (x.ln() + y.ln())).exp();
    }
    // In this order nothing overflows before the density does.
    near * (far / standard_density(c, c)) * c * (1.0 + z.correction)
}

/// The density of the logarithm of the odds, `x^a y^b / B(a, b)`, for `a, b > 0` and `0 < x < 1`, `y = 1 - x`.
#[rustfmt::skip]
pub(crate) fn density_by_odds(a: f64, b: f64, x: f64, y: f64) -> f64 {
    let (value, ln) = power_terms(a, b, x, y);
    // The product underflows before the density does.
    if value.is_normal() {
        value
    } else {
        ln.exp()
    }
}

/// `t - ln(1 + t)` for `t >= 0`.
#[rustfmt::skip]
fn log_deficit(t: f64) -> f64 {
    if t >= 1.0 {
        return t - t.ln_1p();
    }
    // ln(1 + t) = 2 artanh(v) with v = t / (2 + t) <= 1/3 (DLMF 4.6.4).
    let v = t / (2.0 + t);
    let square = v * v;
    let mut power = 2.0 * v;
    let mut rest = 0.0;
    for k in 1..18 {
        power *= square;
        rest += power / f64::from(2 * k + 1);
    }
    t * v - rest
}

/// `u - (1 - exp(-u))` for `0 <= u <= 1`. [`integral`] asks for no more: it takes over only from about 100
/// for the larger shape, where the integrand is negligible long before.
#[rustfmt::skip]
fn exponential_deficit(u: f64) -> f64 {
    let mut term = u;
    let mut sum = 0.0;
    for k in 2..20 {
        term *= -u / f64::from(k);
        sum -= term;
    }
    sum
}

/// Terms of [`continued_fraction`] before [`integral`] takes over.
#[rustfmt::skip]
const TERMS: u32 = 100;

/// `I_x(a, b) / (x^a y^b / B(a, b))` for `x` up to about the mean `a / (a + b)`: the
/// continued fraction DLMF 8.17.22, evaluated forwards by the modified Lentz method (DLMF 3.10(iii)).
/// `None` if it has not converged after [`TERMS`] terms, as for two large shapes next to the mean, or has
/// lost two digits, as for `x` next to 1.
#[rustfmt::skip]
fn continued_fraction(a: f64, b: f64, x: f64) -> Option<f64> {
    const TINY: f64 = 1e-290;
    let (mut f, mut c, mut d) = (1.0, 1.0, 0.0);
    for n in 1..=TERMS {
        let m = f64::from(n / 2);
        let ends = (a + 2.0 * m, b - m);
        let term = if n % 2 == 0 {
            m / (ends.0 - 1.0) * (ends.1 / ends.0) * x
        } else {
            -(a + m) / ends.0 * ((a + b + m) / (ends.0 + 1.0)) * x
        };
        d = 1.0 / nonzero(1.0 + term * d, TINY);
        c = nonzero(1.0 + term / c, TINY);
        let change = c * d;
        f *= change;
        if (change - 1.0).abs() <= f64::EPSILON {
            return (f >= 0.01).then(|| 1.0 / (a * f));
        }
    }
    None
}

#[rustfmt::skip]
fn nonzero(v: f64, tiny: f64) -> f64 {
    if v == 0.0 {
        tiny
    } else {
        v
    }
}

/// `I_x(a, b) / (x^a y^b / B(a, b))` for `x` up to about the mean, given `below = a - (a + b) x`.
///
/// With `t = x e^-u` in the integral of `t^(a-1) (1 - t)^(b-1)` it is `1 / y` times the integral over `u` from 0 to
/// infinity of `exp(-a u) (1 + r)^(b-1)`, `r = (x / y) (1 - e^-u)`. For `b >= 1` the exponent is written as
///
/// `-((below + x) / y) u - (b - 1) ((x / y) (u - 1 + e^-u) + r - ln(1 + r))`,
///
/// where no term is positive, so nothing cancels for large shapes. With `u = w exp(t - e^-t)` and `w` the
/// width of the integrand, the trapezoidal rule converges exponentially (Takahasi and Mori, Publ. RIMS 9 (1974)
/// 721-741).
#[rustfmt::skip]
fn integral(a: f64, b: f64, x: f64, y: f64, below: f64) -> f64 {
    let (odds, excess) = (x / y, b - 1.0);
    let slope = (below + x).max(0.0) / y;
    let width = if excess >= 0.0 {
        2.0 / (slope + (slope * slope + 2.0 * excess * odds / y).sqrt())
    } else {
        1.0 / a
    };
    let term = |t: f64| {
        let decay = (-t).exp();
        let u = width * (t - decay).exp();
        let r = -odds * (-u).exp_m1();
        let exponent = if excess >= 0.0 {
            slope * u + excess * (odds * exponential_deficit(u) + log_deficit(r))
        } else {
            a * u - excess * r.ln_1p()
        };
        (-exponent).exp() * u * (1.0 + decay)
    };
    STEP * sum_outwards(term) / y
}

/// The step of the trapezoidal rule in [`integral`].
#[rustfmt::skip]
const STEP: f64 = 0.1;

/// The sum of `term(STEP i)` over the whole numbers `i`, from 0 outwards until the terms are negligible.
#[rustfmt::skip]
fn sum_outwards(term: impl Fn(f64) -> f64) -> f64 {
    let mut sum = term(0.0);
    let mut negligible = |i: i32| {
        let t = term(STEP * f64::from(i));
        sum += t;
        t <= 1e-18 * sum
    };
    // `any` stops at the first negligible term.
    (1..1000).any(&mut negligible);
    (-1000..0).rev().any(&mut negligible);
    sum
}

/// `a - (a + b) x`, from the smaller one of `x` and `y`: how far `x` lies below the mean.
#[rustfmt::skip]
fn below_mean(a: f64, b: f64, x: f64, y: f64) -> f64 {
    let c = a + b;
    // The rounding error of c (Knuth's two-sum).
    let part = c - a;
    let c_rest = (a - (c - part)) + (b - part);
    if x <= y {
        -(x.mul_add(c, -a) + x * c_rest)
    } else {
        y.mul_add(c, -b) + y * c_rest
    }
}

/// Where `y` is smaller, [`continued_fraction`] loses digits.
#[rustfmt::skip]
const NEAR: f64 = 1e-3;

/// The lower tail for `x` up to about the mean, as a multiple of `x^a y^b / B(a, b)`.
#[rustfmt::skip]
fn lower_ratio(a: f64, b: f64, x: f64, y: f64, below: f64) -> f64 {
    // Next to 1, `x` alone does not tell how near it is.
    let fraction = if y >= NEAR {
        continued_fraction(a, b, x)
    } else {
        None
    };
    fraction.unwrap_or_else(|| integral(a, b, x, y, below))
}

/// `I_x(a, b)` and `1 - I_x(a, b)` for `a, b > 0` and `0 <= x <= 1`, `y = 1 - x`.
#[rustfmt::skip]
pub(crate) fn tails(a: f64, b: f64, x: f64, y: f64) -> (f64, f64) {
    if [a, b, x, y].iter().any(|v| v.is_nan()) {
        return (f64::NAN, f64::NAN);
    }
    if x <= 0.0 {
        return (0.0, 1.0);
    }
    if y <= 0.0 {
        return (1.0, 0.0);
    }
    if x <= SMALL {
        return if b <= LARGE {
            let lower = tails(a, b, x * LIFT, y).0 * LIFT.powf(-a);
            (lower, 1.0 - lower)
        } else {
            tails(a, b / LIFT, x * LIFT, y)
        };
    }
    if y <= SMALL {
        let (upper, lower) = tails(b, a, y, x);
        return (lower, upper);
    }
    let (terms, _) = power_terms(a, b, x, y);
    let below = below_mean(a, b, x, y);
    if below >= 0.0 {
        let lower = (terms * lower_ratio(a, b, x, y, below)).min(1.0);
        (lower, 1.0 - lower)
    } else {
        let upper = (terms * lower_ratio(b, a, y, x, -below)).min(1.0);
        (1.0 - upper, upper)
    }
}

/// A quantile `x` with `y = 1 - x` and `ln(x / y)`, which has digits where `x` or `y` underflows.
#[derive(Clone, Copy)]
#[rustfmt::skip]
pub(crate) struct Quantile {
    pub(crate) x: f64,
    pub(crate) y: f64,
    pub(crate) log_odds: f64,
}

#[rustfmt::skip]
impl Quantile {
    /// The same point seen from the other end.
    pub(crate) fn mirrored(self) -> Self {
        Quantile {
            x: self.y,
            y: self.x,
            log_odds: -self.log_odds,
        }
    }

    /// The point whose logarithm of the odds is larger by `step`. `x` and `y` keep their relative
    /// accuracy, however small they are.
    fn moved(self, step: f64) -> Self {
        // Divided by the larger one of the two factors, which can overflow.
        let (up, down) = ((step.min(0.0)).exp(), (-step.max(0.0)).exp());
        let (x, y) = (self.x * up, self.y * down);
        Quantile {
            x: x / (x + y),
            y: y / (x + y),
            log_odds: self.log_odds + step,
        }
    }

    /// `factor * x / y`, also where `x` or `y` has no digits.
    pub(crate) fn odds_times(self, factor: f64) -> f64 {
        let odds = factor * (self.x / self.y);
        if self.x >= SMALL && self.y >= SMALL && odds.is_normal() {
            odds
        } else {
            (self.log_odds + factor.ln()).exp()
        }
    }

    /// The square root of `x / y`, likewise; the quotient itself can overflow.
    pub(crate) fn root_of_odds(self) -> f64 {
        if self.x >= SMALL && self.y >= SMALL {
            (self.x / self.y).sqrt()
        } else {
            (self.log_odds / 2.0).exp()
        }
    }

    /// The point with this logarithm of the odds `x / y`.
    fn at(log_odds: f64) -> Self {
        Quantile {
            x: 1.0 / (1.0 + (-log_odds).exp()),
            y: 1.0 / (1.0 + log_odds.exp()),
            log_odds,
        }
    }
}

/// The logarithm of `(p a B(a, b))^(1/a)`, given `ln p`: the quantile where it is so small that the
/// density is a pure power up to there.
#[rustfmt::skip]
fn ln_small_quantile(a: f64, b: f64, ln_p: f64) -> f64 {
    // B(a, b) from the terms at the mean, which are of its size.
    let c = a + b;
    let (x, y) = (a / c, b / c);
    let (_, ln_terms) = power_terms(a, b, x, y);
    // From the smaller one of the two, because the other can round to 1.
    let ln_y = if x <= y { (-x).ln_1p() } else { y.ln() };
    x.ln() + (ln_p + a.ln() + b * ln_y - ln_terms) / a
}

/// The quantile where it is about to be no normal number any more, if it is.
#[rustfmt::skip]
fn tiny_quantile(a: f64, b: f64, ln_p: f64) -> Option<Quantile> {
    let ln_x = ln_small_quantile(a, b, ln_p);
    (ln_x <= -700.0 && ln_x + a.max(b).ln() <= -40.0).then(|| Quantile {
        x: ln_x.exp(),
        y: 1.0,
        log_odds: ln_x,
    })
}

/// The point with `I_x(a, b) = p`, for `a, b > 0`, `0 < p < 1` and `q = 1 - p`, of which the smaller one
/// must be exact.
#[rustfmt::skip]
pub(crate) fn quantile(a: f64, b: f64, p: f64, q: f64) -> Quantile {
    if [a, b, p, q].iter().any(|v| v.is_nan()) {
        return Quantile::at(f64::NAN);
    }
    let (ln_p, ln_q) = if p <= q {
        (p.ln(), (-p).ln_1p())
    } else {
        ((-q).ln_1p(), q.ln())
    };
    if let Some(end) = tiny_quantile(a, b, ln_p) {
        return end;
    }
    if let Some(end) = tiny_quantile(b, a, ln_q) {
        return end.mirrored();
    }
    if p <= q {
        lower_quantile(a, b, p, ln_p)
    } else {
        lower_quantile(b, a, q, ln_q).mirrored()
    }
}

/// [`quantile`] for `p <= 1/2`: Newton's method on `ln I_x(a, b)` in `s = ln(x / y)`. The function is concave
/// in `s` (the density of `s` is log-concave), so after one step the iterates approach the root from
/// below, from every starting point, and no bracket is needed.
#[rustfmt::skip]
fn lower_quantile(a: f64, b: f64, p: f64, ln_p: f64) -> Quantile {
    // Two estimates: the normal approximation, with the bound exp(-z^2 / 2) / 2 for its tail, and that of the
    // pure power, which is below the quantile for b > 1 and above it for b < 1.
    let deviation = (1.0 / a + 1.0 / b).sqrt() * (-2.0 * (2.0 * p).min(1.0).ln()).sqrt();
    let normal = (a / b).ln() - deviation;
    let ln_x = ln_small_quantile(a, b, ln_p);
    let start = if ln_x >= 0.0 {
        normal
    } else if b >= 1.0 {
        normal.max(ln_x - (-ln_x.exp_m1()).ln())
    } else {
        normal.min(ln_x - (-ln_x.exp_m1()).ln())
    };
    let mut point = Quantile::at(start);
    for _ in 0..200 {
        let Quantile { x, y, .. } = point;
        let below = below_mean(a, b, x, y);
        let (terms, ln_terms) = power_terms(a, b, x, y);
        // The tail and its logarithm relative to p; the tail over the terms is the inverse of the
        // derivative of the logarithm.
        let (ratio, tail) = if below >= 0.0 {
            let ratio = lower_ratio(a, b, x, y, below);
            (ratio, terms * ratio)
        } else {
            let tail = 1.0 - terms * lower_ratio(b, a, y, x, -below);
            (tail / terms, tail)
        };
        let residual = if tail >= 1e-290 && p >= 1e-290 {
            (tail / p).ln()
        } else {
            ln_terms + ratio.ln() - ln_p
        };
        let step = -residual * ratio;
        point = point.moved(step);
        // The error after a step is of the order of its square, in units of the width.
        if step.abs() <= 1e-8 * ratio.min(1.0) {
            break;
        }
    }
    point
}
