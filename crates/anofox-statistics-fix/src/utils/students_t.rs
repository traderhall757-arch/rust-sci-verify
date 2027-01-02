//! The tails and the quantiles of Student's t distribution.

use crate::utils::dist::normal_tail;
use std::f64::consts::{FRAC_1_PI, FRAC_2_SQRT_PI, LN_2};

/// From here on the distribution is the normal one, to far more digits than a double has.
/// Infinitely many degrees of freedom are taken for this number.
const NORMAL_DF: f64 = 1e100;

/// The coefficients `p_n`, `n = 1, 2, ...`, of the expansion in [`tail_at`]:
/// `p_n = -1 / (2 (2n + 1)!) + (1 / n) sum_(m=1)^(n-1) (m / 2 - n) p_(n-m) / (2m + 1)!`, `p_0 = 1`.
const TAIL_COEFFICIENTS: [f64; 8] = [
    -8.333_333_333_333_333e-2,
    6.25e-3,
    -5.042_989_417_989_418e-4,
    4.343_722_442_680_776e-5,
    -3.896_385_732_323_232e-6,
    3.583_335_463_450_790_8e-7,
    -3.349_747_072_060_578e-8,
    3.167_585_434_316_114_8e-9,
];

/// `Gamma(a + 1/2) / (Gamma(a) sqrt(a - 1/4))` for `a >= 15`, by its expansion in
/// `1 / (a - 1/4)^2` (DLMF 5.11.14).
fn gamma_ratio(a: f64) -> f64 {
    let s = 1.0 / ((a - 0.25) * (a - 0.25));
    1.0 + s
        * (1.0 / 64.0
            + s * (-19.0 / 8192.0
                + s * (631.0 / 524_288.0
                    + s * (-174_317.0 / 134_217_728.0 + s * (20_491_783.0 / 8_589_934_592.0)))))
}

/// `P(T > t)` for `df > 0` degrees of freedom; NaN for a NaN.
pub(crate) fn tail(t: f64, df: f64) -> f64 {
    let df = df.min(NORMAL_DF);
    tail_at(t / df.sqrt(), df)
}

/// `ln(1 + w^2)` for `w >= 0`, also where the square is no double.
fn log_square(w: f64) -> f64 {
    if w > 1e9 {
        2.0 * w.ln()
    } else {
        (w * w).ln_1p()
    }
}

/// `P(T > w sqrt(df))`. For `w >= 0` it is half of the regularized incomplete beta function
/// `I_x(a, 1/2)`, `a = df / 2`, `x = 1 / (1 + w^2)`.
///
/// `I_x(a, 1/2) = I_x(a + n, 1/2) + sum_(k=0)^(n-1) T_k` with positive terms
/// `T_0 = x^a sqrt(1 - x) / (a B(a, 1/2))`, `T_(k+1) = T_k x (a + k + 1/2) / (a + k + 1)`
/// (DLMF 8.17.20) raises the first parameter to 15 or more. There the expansion for large `a` of
/// DiDonato and Morris (ACM Trans. Math. Softw. 18 (1992) 360-373, section 9), with
/// `b = 1/2`, `s = a - 1/4` and `u = -s ln x`, is
///
/// `I_x(a, 1/2) = Gamma(a + 1/2) / (Gamma(a) sqrt(s)) sum_(n>=0) p_n J_n`, `p_0 = 1`,
///
/// `J_0 = erfc(sqrt(u))` and
/// `J_n = ((2n - 3/2) (2n - 1/2) J_(n-1) + (u + 2n - 1/2) sqrt(u / pi) exp(-u) (ln(x) / 2)^(2n - 2)) / (4 s^2)`.
/// Nothing cancels in any of these, so small tails keep their digits, and the cost does not grow
/// with `df`. For `x < 1/2` the sum runs on until its terms are negligible, and is all of the tail.
pub(crate) fn tail_at(w: f64, df: f64) -> f64 {
    if w < 0.0 {
        return 1.0 - tail_at(-w, df);
    }
    if w == f64::INFINITY {
        return 0.0;
    }
    // -ln x, and sqrt(1 - x).
    let log = log_square(w);
    let root = if w > 1e9 {
        1.0
    } else {
        w / (1.0 + w * w).sqrt()
    };
    let x = (-log).exp();
    let start = df / 2.0;
    let mut a = start;
    // Terms relative to T_0, and Gamma(a + 1/2) / Gamma(a) relative to its value at the end.
    let (mut term, mut sum, mut gamma) = (1.0, 0.0, 1.0);
    // At most 15 terms bring a to 15, and 57 halvings a term below 1e-17.
    for _ in 0..100 {
        if a >= 15.0 && (x >= 0.5 || term <= 1e-17 * sum) {
            break;
        }
        sum += term;
        term *= x * (a + 0.5) / (a + 1.0);
        gamma *= a / (a + 0.5);
        a += 1.0;
    }
    let s = a - 0.25;
    let ratio = gamma_ratio(a);
    // Half of the sum of the T_k.
    let first = gamma * ratio * s.sqrt() * (0.5 * FRAC_2_SQRT_PI) * root / start;
    let near = 0.5 * first * sum * (-start * log).exp();
    if x < 0.5 {
        return near;
    }

    let u = s * log;
    let h = (u * FRAC_1_PI).sqrt() * (-u).exp();
    let erfc = 2.0 * normal_tail((2.0 * u).sqrt());
    let (mut j, mut power, mut series) = (erfc, h, 0.0);
    for (n, p) in TAIL_COEFFICIENTS.iter().enumerate() {
        let m = 2.0 * n as f64 + 0.5;
        j = (m * (m + 1.0) * j + (u + m + 1.0) * power) / (4.0 * s * s);
        power *= 0.25 * log * log;
        series += p * j;
    }
    near + 0.5 * ratio * (erfc + series)
}

/// The density at 0.
fn density_at_zero(df: f64) -> f64 {
    // Gamma(a + 1/2) / Gamma(a) from its value at an argument above 15.
    let start = 0.5 * df;
    let steps = (16.0 - start).max(0.0).floor();
    let ratio = (0..steps as i32).map(|i| {
        let a = start + f64::from(i);
        a / (a + 0.5)
    });
    let a = start + steps;
    ratio.product::<f64>() * gamma_ratio(a) * ((a - 0.25) / df).sqrt() * FRAC_1_PI.sqrt()
}

/// `t f(t)` at `t = w sqrt(df)` with the density `f`, for `w > 0`: the density of `ln |T|`, halved.
fn log_density(w: f64, df: f64) -> f64 {
    let scale = density_at_zero(df) * df.sqrt();
    scale * (w.ln() - 0.5 * (df + 1.0) * log_square(w)).exp()
}

/// How fast the logarithm of `P(T > w sqrt(df))` falls with `ln w`, for `w > 0`.
pub(crate) fn log_slope(w: f64, df: f64) -> f64 {
    log_density(w, df) / tail_at(w, df)
}

/// `P(|T| < w sqrt(df))` for `w > 0`: 1 less the tails where `w > 1`, and below that the incomplete beta function
/// of `y = w^2 / (1 + w^2)` with the parameters 1/2 and `df / 2`, as a sum of positive terms (DLMF 8.17.8).
fn center(w: f64, df: f64) -> f64 {
    if w > 1.0 {
        return 1.0 - 2.0 * tail_at(w, df);
    }
    let y = w * w / (1.0 + w * w);
    let (mut term, mut sum) = (1.0, 1.0);
    for i in 0..1000 {
        let k = f64::from(i) + 0.5;
        term *= y * (0.5 * df + k) / (1.0 + k);
        sum += term;
        if term <= 1e-17 * sum {
            break;
        }
    }
    2.0 * log_density(w, df) * sum
}

/// The `t` with `P(T <= t) = p` for `df > 0` degrees of freedom; NaN for `p` outside [0, 1].
///
/// Newton's method on the logarithm of the tail, or of the area in the middle where that is the
/// smaller one, as a function of `ln w`, `w = t / sqrt(df)`. Both are concave, because the density of `ln |T|` is
/// log-concave. So from a start on the right side of the root, where a bound of the tail or of the
/// area has the value, the iterates approach it from that side, and no bracket is needed.
pub(crate) fn quantile(p: f64, df: f64) -> f64 {
    if !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    let df = df.min(NORMAL_DF);
    let scale = df.sqrt();
    if p < 0.5 {
        return -scale * quantile_above(p, 1.0 - 2.0 * p, df);
    }
    scale * quantile_above(1.0 - p, 2.0 * p - 1.0, df)
}

/// The `w >= 0` with `P(T > w sqrt(df)) = upper` and `P(|T| < w sqrt(df)) = middle`.
pub(crate) fn quantile_above(upper: f64, middle: f64, df: f64) -> f64 {
    if middle == 0.0 {
        return 0.0;
    }
    if upper == 0.0 {
        return f64::INFINITY;
    }
    let mut w = if middle < 0.5 {
        // P(|T| < t) <= 2 t f(0)
        0.5 * middle / (density_at_zero(df) * df.sqrt())
    } else {
        // P(T > w sqrt(df)) <= (1 + w^2)^(-df / 2) / 2, and no start is above the largest double.
        let half = -(LN_2 + upper.ln()) / df;
        (half.exp() * (-(-2.0 * half).exp_m1()).sqrt()).min(f64::MAX)
    };
    for _ in 0..100 {
        let step = if middle < 0.5 {
            let area = center(w, df);
            (middle / area).ln() * area / (2.0 * log_density(w, df))
        } else {
            (tail_at(w, df) / upper).ln() / log_slope(w, df)
        };
        w *= step.exp();
        // The next step would be of the order of the square of this one. No double is above infinity.
        if step.abs() <= 1e-9 || w == f64::INFINITY {
            break;
        }
    }
    w
}
