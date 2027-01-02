use core::f64::consts::PI;

use libm::{ceil, copysign, fma};

use super::gamma;
use crate::primitive::Primitive;

/// The most terms that `continued_fraction`, `power_series` and the sum in `small_shape` take. Each
/// stops at the rounding level long before (`continued_fraction` needs of the order of
/// `sqrt(min(a, b))` terms near the mean), so this only bounds the work if they never get there.
const MAX_TERMS: u32 = 1_000_000;

/// The regularized incomplete beta function I_x(a, b) for `a, b > 0` and `0 <= x <= 1`, and NaN
/// elsewhere and for an infinite `a` or `b`.
pub(crate) fn inc_beta(a: f64, b: f64, x: f64) -> f64 {
    if !(in_domain(a, b) && (0.0..=1.0).contains(&x)) {
        return f64::NAN;
    }
    if a + b == f64::INFINITY {
        // The distribution is a step at its mean, which depends on the ratio alone.
        return inc_beta(a / 4.0, b / 4.0, x);
    }
    let y = 1.0 - x;
    let scale = power_scale(a, b);
    inc_beta_tails(a, b, x, y, scale, power_exponent(a, b, x, y)).lower
}

/// Whether both parameters are positive and finite.
fn in_domain(a: f64, b: f64) -> bool {
    a > 0.0 && b > 0.0 && a.max(b) <= f64::MAX
}

/// The shape from which [`large_shapes`] is accurate.
const LARGE: f64 = 3000.0;

/// The two tails at a point.
struct Tails {
    /// I_x(a, b)
    lower: f64,
    /// `1 - I_x(a, b)`
    upper: f64,
}

impl Tails {
    fn from_lower(lower: f64) -> Self {
        Self {
            lower,
            upper: 1.0 - lower,
        }
    }

    fn mirrored(self) -> Self {
        Self {
            lower: self.upper,
            upper: self.lower,
        }
    }
}

/// The two tails for finite `a, b > 0`, `0 <= x <= 1` and `y = 1 - x`, given [`power_scale`] and
/// [`power_exponent`]. The larger one is formed as one minus the smaller, so the smaller one
/// has full relative accuracy.
///
/// - For both shapes at least 3000 and `x` close to the mean `a / (a + b)`, by the uniform
///   asymptotic expansion in [`large_shapes`]. The continued fraction needs of the order of
///   `sqrt(min(a, b))` terms there.
/// - For `b` up to 1/2, with `x` near 1, where most of the distribution lies, by [`tiny_shape`]. The
///   other methods lose digits of the lower tail there. For a small `a` it is the upper tail that
///   loses them, which no caller uses.
/// - For one shape at least 15 and the other at most 3000, with `x` on the larger one's side of
///   1/2, by [`small_shape`]. The continued fraction converges slowly near the mean there and
///   rounds badly when the small shape is near 0.
/// - Elsewhere, by [`continued_fraction`] for the tail on the side of the mean where `x` lies.
fn inc_beta_tails(a: f64, b: f64, x: f64, y: f64, scale: f64, (d, e): (f64, f64)) -> Tails {
    if x == 0.0 {
        return Tails::from_lower(0.0);
    }
    if y == 0.0 {
        return Tails::from_lower(1.0);
    }
    let power = scale * (-e).exp();
    let special = if a >= LARGE && b >= LARGE {
        large_shapes(a, b, d, e, power)
    } else if b <= 0.5 && y <= 0.5 && a * y <= 1.0 {
        Some(tiny_shape(b, a, y).mirrored())
    } else if b <= LARGE && a >= 15.0 && x >= 0.5 {
        small_shape(a, b, x, y, (-y).ln_1p(), power)
    } else if a <= LARGE && b >= 15.0 && x <= 0.5 {
        small_shape(b, a, y, x, (-x).ln_1p(), power).map(Tails::mirrored)
    } else {
        None
    };
    if let Some(tails) = special {
        tails
    } else if d <= 0.0 {
        Tails::from_lower(power / (a * continued_fraction(a, b, x)))
    } else {
        Tails::from_lower(power / (b * continued_fraction(b, a, y))).mirrored()
    }
}

/// The two tails for `a <= 1/2`, `x <= 1/2` and `b x <= 1`. `I_x(a, b)` can be close to 1 here, and
/// its logarithm, which is then of the size of `a`, keeps the digits of both tails. It comes from
/// the series `I_x(a, b) = x^a / (a B(a, b)) (1 + a sum_(n>=1) (1 - b)_n x^n / (n! (a + n)))` (DLMF
/// 8.17.7), in which little cancels for these arguments.
fn tiny_shape(a: f64, b: f64, x: f64) -> Tails {
    let mut term = 1.0;
    let mut sum = 0.0;
    for n in 1..60 {
        let n = f64::from(n);
        term *= (n - b) / n * x;
        sum += term / (a + n);
    }
    let ln_lower = a * x.ln() - ln_a_beta_small_a(a, b) + (a * sum).ln_1p();
    Tails {
        lower: ln_lower.exp(),
        upper: -ln_lower.exp_m1(),
    }
}

/// The continued fraction `f` of DLMF 8.17.22, with `I_x(a, b) = x^a (1 - x)^b / (a B(a, b)) / f`,
/// for `x` below the mean `a / (a + b)`, by the recurrences for the ratios of successive numerators
/// and denominators (DLMF 1.12), which are positive there.
fn continued_fraction(a: f64, b: f64, x: f64) -> f64 {
    let mut value = 1.0;
    let mut c = 1.0;
    let mut d = 0.0;
    for n in 1..=MAX_TERMS {
        let m = f64::from(n / 2);
        // The products of two shapes could overflow.
        let partial = if n % 2 == 0 {
            (m / (a + 2.0 * m - 1.0)) * ((b - m) / (a + 2.0 * m)) * x
        } else {
            -((a + m) / (a + 2.0 * m)) * ((a + b + m) / (a + 2.0 * m + 1.0)) * x
        };
        c = 1.0 + partial / c;
        d = 1.0 / (1.0 + partial * d);
        let change = c * d;
        value *= change;
        if (change - 1.0).abs() <= f64::EPSILON {
            break;
        }
    }
    value
}

/// `I_x(a, b)` and `1 - I_x(a, b)` for `a >= 15`, `b <= 3000` and `1/2 <= x < 1`, given `x`,
/// `y = 1 - x`, `ln x` and `power = x^a y^b / B(a, b)`.
///
/// Where `y (a + b) <= b`, `1 - I_x(a, b) = I_y(b, a)` is the series of `power_series`. Otherwise,
/// with `b0 = b - n` in `(0, 1]`, the recurrence DLMF 8.17.20 gives
///
/// `I_x(a, b) = I_x(a, b0) + sum_(k=0)^(n-1) T_k`, `T_k = x^a y^(b0+k) / ((b0 + k) B(a, b0 + k))`,
/// `T_(k+1) = T_k y (a + b0 + k) / (b0 + k + 1)`,
///
/// (DiDonato and Morris, ACM TOMS 18 (1992) 360-373, BUP), with `I_x(a, b0)` from `bgrat`. Here
/// each ratio is at least about 1, so the sum starts from its largest term, `T_(n-1)`, formed by
/// `power_terms`, and works down; terms too small for a double then underflow harmlessly, and where
/// `I_x(a, b0)` underflows too, the sum alone is `I`. `None` where both underflow.
fn small_shape(a: f64, b: f64, x: f64, y: f64, ln_x: f64, power: f64) -> Option<Tails> {
    if y * (a + b) <= b {
        return Some(Tails::from_lower(power_series(b, a, y, power)).mirrored());
    }
    let mut k = ceil(b) - 1.0;
    let b0 = b - k;
    let mut sum = 0.0;
    if k >= 1.0 {
        let mut term = power_terms(b - 1.0, a, y, x) / (b - 1.0);
        sum = term;
        while k >= 2.0 {
            k -= 1.0;
            term *= (b0 + k) / (y * (a + b0 + k - 1.0));
            sum += term;
        }
    }
    let lower = match bgrat(a, b0, ln_x) {
        Some(i0) => i0 + sum,
        None if sum >= 1e-290 => sum,
        None => return None,
    };
    Some(Tails::from_lower(lower))
}

/// `I_x(a, b)` for `a >= 15` and `0 < b <= 1`, given `ln x` for `1/2 <= x < 1`, by the asymptotic
/// expansion for large `a` of DiDonato and Morris, ACM TOMS 18 (1992) 360-373, section 9 (their
/// BGRAT, after Temme's expansion in the incomplete gamma function). With `T = a + (b - 1) / 2` and
/// `u = -T ln x`,
///
/// `I_x(a, b) = Gamma(a + b) / (Gamma(a) T^b) (Q(b, u) + H sum_n p_n J_n)`,
///
/// where `H = u^b e^-u / Gamma(b)`, `p_0 = 1`,
/// `p_n = (b - 1) / (2n + 1)! + (1 / n) sum_(m=1)^(n-1) (m b - n) p_(n-m) / (2m + 1)!`,
/// `J_0 = Q(b, u) / H` and `J_n = ((b + 2n - 2) (b + 2n - 1) J_(n-1) + (u + b + 2n - 1) (ln(x) /
/// 2)^(2n - 2)) / (4 T^2)`. Each term is at most the previous one's size times `(ln x)^2 / (4 T^2)`
/// or `1 / T^2`, so for `x >= 1/2` and `a >= 15` fewer than 30 terms reach the rounding level.
/// `Gamma(a + b) / (Gamma(a) T^b)` is `R(a) / R(a + b) exp(b ln(1 + (b + 1) / (2 T)) - a g(b / a))`
/// with `R` from `gamma::rgamma_scaled` and `g(t) = t - ln(1 + t)`, every term small. `None` where
/// `H` underflows.
fn bgrat(a: f64, b: f64, ln_x: f64) -> Option<f64> {
    let t = a + (b - 1.0) / 2.0;
    let u = -t * ln_x;
    let h = gamma::gamma_power_terms(b, u);
    if h <= f64::MIN_POSITIVE {
        return None;
    }
    let q = gamma::upper_inc_gamma(b, u);
    let (c, _) = sum_and_error(a, b);
    let ratio = gamma::rgamma_scaled(a) / gamma::rgamma_scaled(c)
        * (b * ((b + 1.0) / (2.0 * t)).ln_1p() - gamma::rlog1_near_zero(a, b)).exp();
    let l2 = (ln_x / 2.0) * (ln_x / 2.0);
    let t4 = 4.0 * t * t;
    // p[n] and (2n + 1)!
    let mut p = [0.0; 30];
    let mut odd_fact = [0.0; 30];
    p[0] = 1.0;
    odd_fact[0] = 1.0;
    let start = q / h;
    let mut j = start;
    let mut l2_pow = 1.0;
    let mut sum = 0.0;
    for n in 1..30 {
        let nf = n as f64;
        odd_fact[n] = odd_fact[n - 1] * (2.0 * nf) * (2.0 * nf + 1.0);
        let mut s = 0.0;
        for m in 1..n {
            s += (m as f64 * b - nf) * p[n - m] / odd_fact[m];
        }
        p[n] = s / nf + (b - 1.0) / odd_fact[n];
        let b2 = b + 2.0 * nf - 2.0;
        j = (b2 * (b2 + 1.0) * j + (u + b2 + 1.0) * l2_pow) / t4;
        l2_pow *= l2;
        let term = p[n] * j;
        sum += term;
        if term.abs() <= f64::EPSILON * start {
            break;
        }
    }
    Some(ratio * (q + h * sum))
}

/// `I_x(a, b) = power / a sum_n (a + b)_n / (a + 1)_n x^n` (DLMF 8.17.8 with the Pochhammer symbols
/// of DLMF 5.2.4), given `power = x^a (1 - x)^b / B(a, b)`. All terms are positive, so nothing
/// cancels; it is used where `(a + b) x <= a`, so the terms shrink from the start.
fn power_series(a: f64, b: f64, x: f64, power: f64) -> f64 {
    let mut term = 1.0;
    let mut sum = 1.0;
    for n in 0..MAX_TERMS {
        let n = f64::from(n);
        term *= (a + b + n) / (a + 1.0 + n) * x;
        sum += term;
        if term <= sum * f64::EPSILON {
            break;
        }
    }
    power / a * sum
}

/// `x^a y^b / B(a, b)` for finite `a, b > 0`, `0 < x < 1` and `y = 1 - x`.
///
/// Forming the logarithms of the factors separately, as in
/// `ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a ln x + b ln(1 - x)`, rounds terms far larger
/// than their sum (1e6 at `a = 1e5`), and the exponential turns that absolute error into a relative
/// one. With `c = a + b` and `d = c x - a`, the value equals
///
/// `R(a) R(b) / R(c) exp(-(a g(d / a) + b g(-d / b)))`,
///
/// where `R(z) = z^z e^-z / Gamma(z)` (`gamma::rgamma_scaled`) and `g(t) = t - ln(1 + t) >= 0`,
/// because `a (d / a) + b (-d / b) = 0`. Every term is now of the size of the result's logarithm.
/// This is the form of DiDonato and Morris, ACM TOMS 18 (1992) 360-373 (BRCOMP, with their RLOG1 =
/// g), with Stirling's series for `R` as in Temme, Special Functions (1996), section 11.3. `d` is
/// formed with a fused multiply-add and the rounding error of `a + b`, so it is accurate next to
/// the mean `x = a / (a + b)`, where its terms cancel, and `ln(1 - x)` (from `y`) is used only
/// where `g` is large (`gamma::rlog1_scaled`).
fn power_terms(a: f64, b: f64, x: f64, y: f64) -> f64 {
    power_scale(a, b) * (-power_exponent(a, b, x, y).1).exp()
}

/// `R(a) R(b) / R(a + b)` of `power_terms`.
fn power_scale(a: f64, b: f64) -> f64 {
    let (c, _) = sum_and_error(a, b);
    // R(b) / R(c) first: for tiny a and b, R(a) R(b) alone could underflow.
    gamma::rgamma_scaled(a) * (gamma::rgamma_scaled(b) / gamma::rgamma_scaled(c))
}

/// `d = (a + b) x - a` and `e = a g(d / a) + b g(-d / b) >= 0` of `power_terms`. `d` is formed from
/// the smaller of `x` and `y` (as `b - (a + b) y` from `y`), so it keeps its relative accuracy when
/// the caller knows `y` better than `1 - x`.
fn power_exponent(a: f64, b: f64, x: f64, y: f64) -> (f64, f64) {
    let (c, c_err) = sum_and_error(a, b);
    let d = if x <= y {
        fma(x, c, -a) + x * c_err
    } else {
        -(fma(y, c, -b) + y * c_err)
    };
    // ln(1 + d / a) = ln(x c / a) and ln(1 - d / b) = ln(y c / b), used
    // only where those are far from 0. The products overflow only for
    // subnormal a or b, where n g(t) is then d.
    let e = gamma::rlog1_scaled(a, d, (x * c / a).min(f64::MAX).ln())
        + gamma::rlog1_scaled(b, -d, (y * c / b).min(f64::MAX).ln());
    (d, e)
}

/// The two tails for `a, b >= 3000` and `x` close to the mean, given [`power_exponent`] and the
/// power `x^a (1 - x)^b / B(a, b)`; `None` where `x` is too far from the mean.
fn large_shapes(a: f64, b: f64, d: f64, e: f64, power: f64) -> Option<Tails> {
    let correction = power * normal_correction(a, b, d, e)?;
    let half_erfc = 0.5 * e.sqrt().erfc();
    Some(if d <= 0.0 {
        Tails::from_lower(half_erfc + correction)
    } else {
        Tails::from_lower(half_erfc - correction).mirrored()
    })
}

/// What [`large_shapes`] adds to the normal distribution, divided by the power; `None` where `x` is
/// too far from the mean.
///
/// This is the uniform asymptotic expansion of Temme (Special Functions, 1996, section 11.3.3; SIAM
/// J. Math. Anal. 18 (1987) 1638-1663; DLMF 8.18(ii)), the method that DiDonato and Morris, ACM
/// TOMS 18 (1992) 360-373, use for both shapes large (their BASYM), in the following form. Let
/// `p <= q` be the shapes, `N = p + q`, `r = p / q`, and write `I_x(p, q)` as an integral over `t`.
/// With `t = (p / N) (1 + w)` and `u` defined by
///
/// `psi_2 u^2 = psi(w) = -ln(1 + w) - ln(1 - r w) / r`, `psi_2 = (1 + r) / 2`, `u` of the sign of
/// `w`,
///
/// the exponent `p ln t + q ln(1 - t)` becomes `-A u^2` up to a constant, with `A = p psi_2`, and
///
/// `I_x(p, q) = K sqrt(A / pi) int_(-inf)^(u_x) exp(-A u^2) g(u) du`,
///
/// where `g(u) = u / w(u)` (so `g(0) = 1`), `K = Gamma*(N) / (Gamma*(p) Gamma*(q))` with `Gamma*`
/// the gamma function divided by its Stirling approximation, and `A u_x^2 = e`. Integrating the
/// power series `g(u) = sum_k c_k u^k` term by term, with `M_k = int_(-inf)^(u_x) exp(-A u^2) u^k
/// du = (k - 1) / (2 A) M_(k-2) - u_x^(k-1) e^-e / (2 A)`, and using that the integral over the
/// whole line is 1 (which fixes the sum of the `M_0` parts to `1 / K`), gives
///
/// `I_x(p, q) = erfc(-u_x sqrt(A)) / 2 + power / p sum_(k>=1) c_k B_k`,
/// `B_k = (k - 1) / (2 A) B_(k-2) - u_x^(k-1)`, `B_(-1) = B_0 = 0`,
///
/// where `K e^-e / (2 sqrt(pi A)) = power / p`. The series is asymptotic in `1 / A`, with an error
/// of the order of `exp(-2 pi A)` from where the power series of `g` stops converging; for
/// `|u_x| <= 1/2` and `p > 3000` it is far below the rounding level after 30 terms.
/// `I_x(a, b) = 1 - I_(1-x)(b, a)` gives the case `a > b`.
fn normal_correction(a: f64, b: f64, d: f64, e: f64) -> Option<f64> {
    let (p, r, sign, d) = if a <= b {
        (a, a / b, 1.0, d)
    } else {
        (b, b / a, -1.0, -d)
    };
    let big_a = p * (1.0 + r) / 2.0;
    let distance = (e / big_a).sqrt();
    // Further out, which is more than 25 standard deviations from the mean, the continued fraction
    // converges fast.
    if distance >= 0.5 {
        return None;
    }
    let u = copysign(distance, d);
    // The k-th term is of the order of (|u| / 2.5)^k or ((k / (2 A))^(1/2) / 2.5)^k.
    let terms = if distance <= 0.05 {
        14
    } else {
        MAX_COEFFICIENTS
    };
    let c = coefficients(r, terms);
    // B_k from B_(k-2) and B_(k-1), starting from B_(-1) = B_0 = 0.
    let mut b_2 = 0.0;
    let mut b_1 = 0.0;
    let mut u_pow = 1.0;
    let mut sum = 0.0;
    for (k, ck) in c.iter().enumerate().take(terms).skip(1) {
        let bk = (k as f64 - 1.0) / (2.0 * big_a) * b_2 - u_pow;
        sum += ck * bk;
        u_pow *= u;
        b_2 = b_1;
        b_1 = bk;
    }
    Some(sign * sum / p)
}

/// The most coefficients that [`normal_correction`] needs.
const MAX_COEFFICIENTS: usize = 30;

/// The first `terms` coefficients of `g(u) = u / w(u) = sum_k c_k u^k` in [`normal_correction`],
/// for the ratio `r = p / q` of the shapes (`0 < r <= 1`).
///
/// With `psi(w) = sum_(n>=2) psi_n w^n`, `psi_n = ((-1)^n + r^(n-1)) / n` (the Taylor series of the
/// logarithms), `u = w h(w)` with `h(w) = sqrt(psi(w) / (psi_2 w^2)) = exp(l(w))`,
/// `l = ln(1 + sum_(m>=1) (psi_(m+2) / psi_2) w^m) / 2`, and `g = h(w(u))`. The Lagrange-Buermann
/// inversion formula (DLMF 1.10.13 in the form `[u^n] H(w(u)) = [w^(n-1)] H'(w) h(w)^-n / n` for
/// `u = w h(w)`) gives `c_0 = 1`, `c_1 = l_1` and `c_n = -[w^n] exp((1 - n) l(w)) / (n - 1)` for
/// `n >= 2`. The logarithm and exponential of the power series use the recurrences of their
/// derivatives (Knuth, TAOCP vol. 2, 4.7). Every coefficient here is at most about 1 in size, so
/// nothing cancels.
fn coefficients(r: f64, terms: usize) -> [f64; MAX_COEFFICIENTS] {
    let psi_2 = (1.0 + r) / 2.0;
    // s[m] = psi_(m+2) / psi_2 for m >= 1.
    let mut s = [0.0; MAX_COEFFICIENTS];
    let mut r_pow = r; // r^(n-1) for n = 2
    let mut sign = 1.0; // (-1)^n for n = 2
    for (m, sm) in s.iter_mut().enumerate().take(terms).skip(1) {
        r_pow *= r;
        sign = -sign;
        let n = (m + 2) as f64;
        *sm = (sign + r_pow) / n / psi_2;
    }
    // l = ln(1 + S) / 2, from n L_n = n S_n - sum_(k=1)^(n-1) k L_k S_(n-k).
    let mut l = [0.0; MAX_COEFFICIENTS];
    for n in 1..terms {
        let mut acc = n as f64 * s[n];
        for k in 1..n {
            acc -= k as f64 * l[k] * s[n - k];
        }
        l[n] = acc / n as f64;
    }
    for ln in l.iter_mut() {
        *ln *= 0.5;
    }
    let mut c = [0.0; MAX_COEFFICIENTS];
    c[0] = 1.0;
    c[1] = l[1];
    // F = exp(G), G = (1 - n) l: F_0 = 1, F_m = sum_(k=1)^m k G_k F_(m-k) / m.
    let mut f = [0.0; MAX_COEFFICIENTS];
    for n in 2..terms {
        let scale = 1.0 - n as f64;
        f[0] = 1.0;
        for m in 1..=n {
            let mut acc = 0.0;
            for k in 1..=m {
                acc += k as f64 * scale * l[k] * f[m - k];
            }
            f[m] = acc / m as f64;
        }
        c[n] = -f[n] / (n as f64 - 1.0);
    }
    c
}

/// `a + b` and its rounding error (Dekker's two-sum, Numer. Math. 18 (1971) 224-242).
fn sum_and_error(a: f64, b: f64) -> (f64, f64) {
    let (large, small) = if a >= b { (a, b) } else { (b, a) };
    let sum = large + small;
    (sum, small - (sum - large))
}

/// The point x with I_x(a, b) = p for `a, b > 0` and `0 <= p <= 1`, and NaN elsewhere and for an
/// infinite `a` or `b`.
///
/// Below the median the root of I_x(a, b) = p is sought, and above it that of I_y(b, a) = 1 - p in
/// `y = 1 - x`, so that it is the smaller tail that is matched, to full relative accuracy.
pub(crate) fn inv_inc_beta(a: f64, b: f64, p: f64) -> f64 {
    if !(in_domain(a, b) && (0.0..=1.0).contains(&p)) {
        return f64::NAN;
    }
    if a + b == f64::INFINITY {
        // The distribution is a step at its mean, which depends on the ratio alone.
        return inv_inc_beta(a / 4.0, b / 4.0, p);
    }
    if let Some(x) = small_quantile(a, b, p) {
        return x;
    }
    if let Some(y) = small_quantile(b, a, 1.0 - p) {
        return 1.0 - y;
    }
    if b / a >= 1e230 {
        // The root is inversely proportional to `b` here. It could be subnormal.
        return inv_inc_beta(a, b * TWO_POW_MINUS_512, p) * TWO_POW_MINUS_512;
    }
    if b.max(LARGE) / a <= 1e-17 {
        // No quantile is that far from 1, but for those that `small_quantile` gives. This saves
        // `continued_fraction` a slow case.
        return 1.0;
    }
    if p <= 0.5 {
        lower_quantile(a, b, p).0
    } else {
        lower_quantile(b, a, 1.0 - p).1
    }
}

const TWO_POW_MINUS_512: f64 = 7.458340731200207e-155;

/// The root of `I_x(a, b) = p` where it is so small that two terms of the series in x do,
/// `x^a / (a B(a, b)) (1 + a (1 - b) x / (a + 1))` (DLMF 8.17.7).
fn small_quantile(a: f64, b: f64, p: f64) -> Option<f64> {
    let x = first_term_quantile(a, b, p);
    if b.max(1.0) * x <= 1e-7 {
        Some(x - x * ((1.0 - b) * x / (a + 1.0)))
    } else {
        None
    }
}

/// The x with `x^a / (a B(a, b)) = p`.
fn first_term_quantile(a: f64, b: f64, p: f64) -> f64 {
    ((p.ln() + ln_a_beta(a, b)) / a).exp()
}

/// `ln(a B(a, b))`, with an error of a few ulps of its size.
fn ln_a_beta(a: f64, b: f64) -> f64 {
    if a <= 0.5 {
        ln_a_beta_small_a(a, b)
    } else {
        a.ln() + ln_beta_from_powers(a, b)
    }
}

/// `ln(a B(a, b))` for `0 < a <= 1/2` and finite `b > 0`, as
/// `ln Gamma(1 + a) + (ln Gamma(b) - ln Gamma(b + a))`, with an absolute error of a few ulps of `a`
/// (of the size of the result) rather than of 1: the small-x root divides it by `a`.
/// `ln Gamma(1 + a)` comes from its Taylor series (DLMF 5.7.3). The difference is shifted up to
/// `z >= 10` with `Gamma(z + 1) = z Gamma(z)` (DLMF 5.5.1), each step adding `ln(1 + a / z)`, and
/// there Stirling's formula (DLMF 5.11.1) gives `ln Gamma(z) - ln Gamma(z + a) = a - a ln z - (z +
/// a - 1/2) ln(1 + a / z) + mu(z) - mu(z + a)`, whose terms are all of the size of `a` (`mu` is the
/// remainder of Stirling's series, at most 1/120 there).
fn ln_a_beta_small_a(a: f64, b: f64) -> f64 {
    let mut z = b;
    let mut diff = 0.0;
    while z <= 10.0 {
        diff += (a / z).ln_1p();
        z += 1.0;
    }
    diff += a - a * z.ln() - (z + a - 0.5) * (a / z).ln_1p() + gamma::stirling_rest_decrease(z, a);
    (gamma::ln_gamma_near_two(a) - a.ln_1p()) + diff
}

/// The root `x` of `I_x(a, b) = p`, and `1 - x`, for `0 < p <= 1/2` where [`small_quantile`] does
/// not give it.
///
/// Newton's method on the logarithm of the tail in `s = ln(x / (1 - x))`:
/// `G(s) = ln I_x(a, b) - ln p` is increasing, with `dG/ds = x^a (1 - x)^b / B(a, b) / I_x(a, b)`,
/// and concave, because the density of `s`, which is proportional to `e^(a s) / (1 + e^s)^(a + b)`,
/// is log-concave. So after the first step the iterates approach the root from below, and no
/// bracket is needed. `x` and `y = 1 - x` are both carried along, so that neither is one minus the
/// other.
fn lower_quantile(a: f64, b: f64, p: f64) -> (f64, f64) {
    // Below this a probability is handled through its logarithm, away from the subnormal range.
    const TINY: f64 = 1e-290;
    let scale = power_scale(a, b);
    let start = quantile_start(a, b, p);
    let mut x = 1.0 / (1.0 + (-start).exp());
    let mut y = 1.0 / (1.0 + start.exp());
    if a.min(b) >= 1e25 {
        // The start is right to rounding.
        return (x, y);
    }
    for _ in 0..200 {
        let (d, e) = power_exponent(a, b, x, y);
        let tail = inc_beta_tails(a, b, x, y, scale, (d, e)).lower;
        // The tail over the power is the width of the distribution there, or of its tail.
        let width = if tail <= TINY {
            deep_tail(a, b, x, (d, e), scale)
        } else {
            tail / scale * e.exp()
        };
        let excess = if tail.min(p) <= TINY {
            scale.ln() - e + width.ln() - p.ln()
        } else {
            (tail / p).ln()
        };
        // The first step could be far too long to the left.
        let step = (-excess * width).max(-2.0);
        // To s + step, without an overflow of e^step.
        let (up, down) = (step.min(0.0).exp(), (-step).min(0.0).exp());
        let sum = x * up + y * down;
        x = x * up / sum;
        y = y * down / sum;
        // The next step would be of the order of the square of this one, in units of the width.
        if step.abs() <= (1e-9 * width.min(1.0)).max(1e-15) {
            break;
        }
    }
    (x, y)
}

/// The lower tail over the power `x^a (1 - x)^b / B(a, b)` where the tail is below 1e-290.
fn deep_tail(a: f64, b: f64, x: f64, (d, e): (f64, f64), scale: f64) -> f64 {
    // `None` unless both shapes are above 2400, as `e` is above 600.
    if let Some(correction) = normal_correction(a, b, d, e) {
        // erfc(z) e^(z^2) for `z^2 = e` (DLMF 7.12.1)
        let t = 0.5 / e;
        let series = 1.0 - t * (1.0 - 3.0 * t * (1.0 - 5.0 * t));
        return 0.5 * series / (PI * e).sqrt() / scale + correction;
    }
    1.0 / (a * continued_fraction(a, b, x))
}

/// A starting value in `s = ln(x / (1 - x))` for [`lower_quantile`]; it sets the number of steps
/// and not the root found.
fn quantile_start(a: f64, b: f64, p: f64) -> f64 {
    let mean = a.ln() - b.ln();
    // The root of the first term of the series in x, which is a lower bound for `b >= 1` and an
    // upper bound for `b <= 1`.
    let ln_x = ((p.ln() + ln_a_beta(a, b)) / a).min(0.0);
    let bound = ln_x - (-ln_x.exp_m1()).ln();
    if b <= 1.0 {
        return bound.min(mean);
    }
    if a <= 1.0 {
        return bound;
    }
    // Remark AS R19 and Algorithm AS 109
    // http://www.jstor.org/stable/2346887
    //
    // The approximation given by Carter (1947), which improves the Fisher–Cochran formula, with
    // Hastings’ approximation (cf. Hastings, 1955) for the upper p point of the standard normal
    // distribution.
    let x = (-2.0 * p.ln()).sqrt();
    let y = x - (2.30753 + 0.27061 * x) / (1.0 + (0.99229 + 0.04481 * x) * x);
    let r = (y * y - 3.0) / 6.0;
    let s = 1.0 / (2.0 * a - 1.0);
    let t = 1.0 / (2.0 * b - 1.0);
    let h = 2.0 / (s + t);
    let w = y * (h + r).sqrt() / h - (t - s) * (r + 5.0 / 6.0 - 2.0 / (3.0 * h));
    // x₀ = a / (a + b exp(2w))
    bound.max(mean - 2.0 * w)
}

/// `ln B(a, b)` for `a, b > 0`, and NaN elsewhere, never as a difference of large logarithms.
pub(crate) fn ln_beta(a: f64, b: f64) -> f64 {
    if !(a > 0.0 && b > 0.0) {
        return f64::NAN;
    }
    if a == f64::INFINITY || b == f64::INFINITY {
        return f64::NEG_INFINITY;
    }
    if a + b == f64::INFINITY {
        // The logarithms of the arguments are negligible next to the arguments themselves.
        return 4.0 * ln_beta(a / 4.0, b / 4.0);
    }
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    if a >= 0.75 && b <= 1.25 {
        return ln_beta_near_one(a - 1.0, b - 1.0);
    }
    if a <= 0.5 {
        ln_a_beta_small_a(a, b) - a.ln()
    } else {
        ln_beta_from_powers(a, b)
    }
}

/// `ln B(a, b)` from the form of [`power_terms`], as
/// `-ln(R(a) R(b) / R(a + b)) - a ln(1 + b / a) - b ln(1 + a / b)`.
fn ln_beta_from_powers(a: f64, b: f64) -> f64 {
    let ln_scale =
        gamma::ln_rgamma_scaled(a) + (gamma::ln_rgamma_scaled(b) - gamma::ln_rgamma_scaled(a + b));
    -ln_scale - a * ln_one_plus_ratio(b, a) - b * ln_one_plus_ratio(a, b)
}

/// `ln(1 + x / y)`, also where the ratio overflows.
fn ln_one_plus_ratio(x: f64, y: f64) -> f64 {
    let ratio = x / y;
    if ratio < f64::INFINITY {
        ratio.ln_1p()
    } else {
        x.ln() - y.ln()
    }
}

/// `ln B(1 + s, 1 + t)` for `|s|, |t| <= 1/4`, where `1 + s` and `1 + t` are `f64`s, to full
/// relative accuracy next to the zero at `s = t = 0`. With `ln Gamma(2 + z) = sum_k c_k z^k` (DLMF
/// 5.7.3) and `Gamma(z + 1) = z Gamma(z)` (DLMF 5.5.1) it is
///
/// `-ln((1 + s) (1 + t)) - sum_(k>=2) c_k q_k`, `q_k = (s + t)^k - s^k - t^k`,
///
/// where the terms in `c_1` have cancelled exactly. Each `q_k` is `s t` times `p_k`, with `p_2 = 2`
/// and `p_(k+1) = (s + t) p_k + s^(k-1) + t^(k-1)`.
fn ln_beta_near_one(s: f64, t: f64) -> f64 {
    // Exact: a multiple of 2^-53 of size at most 1/2, as s and t are.
    let h = s + t;
    let (mut s_pow, mut t_pow) = (s, t);
    let mut p = 2.0;
    let mut sum = 0.0;
    for &c in &gamma::LN_GAMMA_NEAR_TWO[1..] {
        sum += c * p;
        p = h * p + (s_pow + t_pow);
        s_pow *= s;
        t_pow *= t;
    }
    -(h + s * t).ln_1p() - s * t * sum
}
